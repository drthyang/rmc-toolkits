### Volume Fit finds a volume named with a Windows path

- A control file that names its volume with a backslash (`> FILENAME :: sub\vol.h5`) gave an error although
  the file was there: "missing" for a picked folder, a refused name with the local server. The name is now
  read as `sub/vol.h5`, as the other pages already do.
- A backslash always separates folders now, also on macOS and Linux.
