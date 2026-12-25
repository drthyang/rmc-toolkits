// SPDX-License-Identifier: AGPL-3.0-or-later
// Copyright (C) 2026 Tsung-Han Yang

// Vitest on one of CI's machines (`--shard=2/3`), run from web_app/frontend:
//
//   npm test -- --config ../../scripts/ci/vitest.shard.config.mjs --shard=2/3
//
// The app's own configuration (limits, setup file, no retries) with two additions:
// - which files the machine runs: spread by the measured times in test-times.json, where Vitest
//   spreads them by count. A time only places a file; a file without one still runs.
// - a report of what it ran, for check_run.py. This repository's artifacts are public, so the
//   report holds file names, counts and times only: no test title and no message.
import { createHash } from 'node:crypto'
import { readFileSync, writeFileSync } from 'node:fs'
import { relative, sep } from 'node:path'
import appConfig from '../../web_app/frontend/vite.config.js'

// Spreading a function or a promise gives nothing: the limits and the setup file would be lost in silence.
if (Object.getPrototypeOf(appConfig) !== Object.prototype) {
  throw new Error('vite.config.js no longer exports a plain object: adapt vitest.shard.config.mjs to it')
}

// Relative to web_app/frontend, where CI starts Vitest (Vite bundles this file, so
// import.meta.url is not a path to count on).
const times = JSON.parse(readFileSync('../../scripts/ci/test-times.json', 'utf8')).vitest
const known = Object.values(times)
const typical = known.reduce((sum, t) => sum + t, 0) / known.length || 1
const seconds = (file) => times[file] ?? typical

const pathOf = (root, moduleId) => relative(root, moduleId).split(sep).join('/')

// Longest first; equal times in path order, so that every machine makes the same plan.
const longestFirst = (files) => [...files].sort((a, b) => seconds(b) - seconds(a) || (a < b ? -1 : 1))

/** The files of each machine: the longest file first, each to the machine with the least work. */
function plan(files, machines) {
  const shares = Array.from({ length: machines }, () => ({ files: [], total: 0 }))
  for (const file of longestFirst(files)) {
    const least = shares.reduce((a, b) => (b.total < a.total ? b : a))
    least.files.push(file)
    least.total += seconds(file)
  }
  return shares.map((share) => share.files)
}

class Sequencer {
  constructor(vitest) {
    this.config = vitest.config
  }

  shard(specs) {
    const { index, count } = this.config.shard
    const path = (spec) => pathOf(this.config.root, spec.moduleId)
    const mine = new Set(plan(specs.map(path), count)[index - 1])
    return specs.filter((spec) => mine.has(path(spec)))
  }

  sort(specs) {
    const path = (spec) => pathOf(this.config.root, spec.moduleId)
    const order = new Map(longestFirst(specs.map(path)).map((file, i) => [file, i]))
    return [...specs].sort((a, b) => order.get(path(a)) - order.get(path(b)))
  }
}

/** The name a report may show: a file of the sealed folder only as a hash (sealed_name in check_run.py). */
const publicName = (file) =>
  file.startsWith('validation/holdout/')
    ? `sealed:${createHash('sha256').update(file).digest('hex').slice(0, 16)}`
    : file

class Report {
  onInit(vitest) {
    this.config = vitest.config
  }

  // Not called when the run dies half-way: then there is no report, which check_run.py refuses.
  onTestRunEnd(modules) {
    const files = modules
      .filter((module) => ['passed', 'failed', 'skipped'].includes(module.state()))
      .map((module) => {
        const states = [...module.children.allTests()].map((test) => test.result().state)
        const count = (state) => states.filter((s) => s === state).length
        const ms = Object.entries(module.diagnostic()).reduce(
          (sum, [key, value]) => (/Duration$|^duration$/.test(key) ? sum + value : sum), 0)
        return {
          file: publicName(pathOf(this.config.root, module.moduleId)),
          tests: states.length,
          skipped: count('skipped'),
          failed: states.length - count('passed') - count('skipped') + (module.state() === 'failed' && !count('failed') ? 1 : 0),
          seconds: Math.round(ms / 10) / 100,
        }
      })
    const { index, count } = this.config.shard
    writeFileSync(process.env.CI_TEST_REPORT, JSON.stringify({ suite: 'vitest', machine: index, machines: count, files }))
  }
}

export default {
  ...appConfig,
  test: {
    ...appConfig.test,
    sequence: { sequencer: Sequencer },
    // The first two are what Vitest itself uses on GitHub.
    reporters: ['default', 'github-actions', new Report()],
  },
}
