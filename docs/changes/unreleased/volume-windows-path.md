### Volume Fit finds a volume named with a Windows path

- A control file that names its volume with a backslash (`> FILENAME :: sub\vol.h5`) gave "missing" although
  the file was there. The name is now read as `sub/vol.h5`, as the other pages already do.
