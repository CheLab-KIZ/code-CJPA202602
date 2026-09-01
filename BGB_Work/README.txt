Code/C08-C28 read their inputs through the relative path
    ../BGB_Work/Amphibian/BSM_14/...
In the working copy, BGB_Work/Amphibian is a link to ../Data.
Recreate it once after cloning, from the repository root:

  Windows (Command Prompt, as administrator or with Developer Mode on):
      mklink /J BGB_Work\Amphibian Data

  Linux or macOS:
      ln -s ../Data BGB_Work/Amphibian

Copying Data into BGB_Work/Amphibian works too, it just doubles the disk use.
