CHARLIE was originally developed to run on biowulf, but it can run on other computing platforms too.
There are a few additional steps to configure CHARLIE.

TODO

1. Clone CHARLIE.

    ```sh
    git clone https://github.com/CCBR/charlie
    ```

1. Initialize your project working directory.

    ```sh

    ```

1. Create a directory of reference files.

1. Edit your project's `config.yaml` for site-specific paths. All platforms
   start with the container pins in the repository's `config/config.yaml`;
   change that template to update the defaults for new workdirs. Existing
   workdirs keep their own configuration.

1. If you are using a SLURM job scheduler on an unknown platform, set
   Snakemake scheduler options in `config/unknown/config.yaml` in your
   workdir and edit the accompanying `cluster.json` for job resources.
