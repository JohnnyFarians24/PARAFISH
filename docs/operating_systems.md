# Windows, macOS and Linux

PARAFISH runs in Docker, which gives it the same Linux on every system. What changes is how Docker is
installed and where the commands are typed. Do the steps of your system, then go on with [Install](install.md).

## What has been tried

Only what someone did is listed as working. *Not tried* does not mean it fails.

| System | How | Date | Result |
|---|---|---|---|
| Linux, Ubuntu 24.04, Intel/AMD | Docker | every change to the code or the image | Works: the image is built, its tests pass, it is installed without the code and finishes a run (GitHub Actions) |
| Linux, Ubuntu 24.04, Intel/AMD | Conda, without Docker | every change to the code | Works: all the tests, with the programs |
| Windows with WSL2 (Ubuntu 20.04) and Docker Desktop | Docker | 27 December 2026, version 1.2.0-rc2 | Installs, downloads the references, and `parafish check` ends with "Ready". A complete run was not recorded in this version |
| Windows with Docker Desktop, commands in PowerShell | Docker | | Not tried |
| macOS, Intel processor | Docker | | Not tried |
| macOS, Apple processor (M1 and later) | Docker, emulating Intel | | Not tried |
| Windows or macOS | Without Docker | | Not supported |

**Tried it on another system?** Do the [tutorial](tutorial.md) and check that the table of OTUs is the same:

```bash
docker compose exec parafish sh -c 'md5sum /data/runs/example_18s/*/analysis/otu_matrix.csv'
# ab8ca83c521f989f916a0944ca6c5aa6
```

Then [open an issue](https://github.com/JohnnyFarians24/PARAFISH/issues) with the system, its version, the
version of PARAFISH and what the command showed, also when it failed. It will be added to the table.

## Linux

1. Install Docker Engine and the Compose plugin with the instructions for your distribution:
   <https://docs.docker.com/engine/install/>.
2. Let your user run it, then log out and in again: `sudo usermod -aG docker $USER`.
3. Check: `docker run --rm hello-world`.

Then [install PARAFISH](install.md) in any terminal.

## Windows

Use WSL2, the Linux that comes with Windows. Files are read much faster there than in the folders of
Windows, and the commands of this guide work as they are written.

1. In PowerShell opened as administrator: `wsl --install -d Ubuntu`. Restart when asked, open **Ubuntu** from
   the Start menu and choose a user name and a password.
2. Install [Docker Desktop](https://docs.docker.com/desktop/setup/install/windows-install/). In its
   **Settings → Resources → WSL integration**, turn on *Ubuntu*.
3. In the Ubuntu window, check: `docker run --rm hello-world`.

Then [install PARAFISH](install.md) **in the Ubuntu window**, in your home folder (`cd ~`), not in `/mnt/c`.

- **Your files.** The home folder of Ubuntu is in the Explorer under *Linux → Ubuntu → home*: drag the reads to
  `parafish/data/reads`.
- **Memory.** WSL takes up to half of the computer's memory. To give it more, write a file `.wslconfig` in your
  Windows user folder, then run `wsl --shutdown` in PowerShell and open Ubuntu and Docker Desktop again:

    ```ini
    [wsl2]
    memory=12GB
    ```

- **Docker Desktop has to be open** for PARAFISH to run. It is free for personal use, education and small
  companies; its [licence](https://docs.docker.com/subscription/desktop-license/) says when it is not.

## macOS

1. Install [Docker Desktop](https://docs.docker.com/desktop/setup/install/mac-install/) for your processor
   (*Apple menu → About This Mac* says which) and open it.
2. In **Settings → Resources**, give it at least 8 GB of memory.
3. On an Apple processor (M1 and later), turn on **Settings → General → Use Rosetta for x86_64/amd64
   emulation**. The image is for Intel, so runs are slower than on a computer with an Intel or AMD
   processor; by how much was not measured.
4. In the Terminal, check: `docker run --rm hello-world`.

Then [install PARAFISH](install.md) in the Terminal.
