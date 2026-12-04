# Running multiomics-core in Docker

> **The configuration wizards are discontinued.** The image no longer starts
> the wizard: its default command, and `docker-run.bat` without arguments,
> print the `run.R` usage and exit. Every mention of the wizard below is out of
> date. To run an analysis, copy a template from `config/templates/`, edit it
> with in-container paths (your data folder is mounted at `/app/data/user`),
> save it in that data folder and pass the command to the launcher:
>
> ```cmd
> docker-run.bat Rscript run.R --config /app/data/user/my_run/config.yaml
> ```
>
> An image built before this change still contains the working wizard. Rebuild
> it once (`docker build -t multiomics-core:latest .`) to get the current code.
>
> This route has not been run end to end yet.

The Docker image bundles **R 4.5.2**, **Bioconductor 3.22**, all
`renv.lock` packages, the wizard, the three example datasets
(proteomics / metabolomics / lipidomics) and pandoc. Once the image is
built (or pulled), the only thing the user needs locally is **Docker
Desktop**.

## When to use Docker vs the native installer

| Use Docker | Use native `install.bat` |
|---|---|
| Different R version than 4.5.2 on the machine | Already on recommended native R 4.5.1 + Rtools 4.5 |
| Bioconductor / RTools install kept failing | Native install worked previously |
| Want a clean isolated env per project | Need maximum performance / no virtualization overhead |
| Sharing the pipeline across multiple machines | Single-user, single-machine |

Docker is an alternative when the native environment is difficult to restore. The native lockfile records R 4.5.1; the Docker image uses R 4.5.2.

## One-time install (Windows)

1. Install **Docker Desktop**:
   <https://www.docker.com/products/docker-desktop>
   - Requires Windows 10/11 64-bit and WSL2 (the installer enables WSL2
     automatically if missing).
   - Reboot after install.
2. Start Docker Desktop. Wait for the tray icon to say **"Engine
   running"** (about 60 seconds on first boot).

Verify in Command Prompt:
```cmd
docker --version
docker info
```
Both should print without errors.

## Build (one-time, ~30 min)

From the repo root:

```cmd
docker-run.bat
```

If the image isn't local, this script builds it from this folder and
then starts the wizard. The build downloads R 4.5.2, all
`renv.lock` packages, and pandoc — that's where the 30 minutes goes.
**You only pay this once per renv.lock change.**

## Run (every subsequent time, ~10 sec)

Same script:

```cmd
docker-run.bat
```

It starts the wizard at <http://localhost:8080>. Open that URL in any
browser. Press **Ctrl+C** in the terminal window to stop.

By default the script mounts two folders next to itself:

| Host folder              | Container path     | Purpose                                |
|--------------------------|--------------------|----------------------------------------|
| `<repo>\user_data\`      | `/app/data/user`   | Your input files (CSV/TSV/XLSX)        |
| `<repo>\outputs\`        | `/app/outputs`     | Generated reports + intermediate files |

Override by setting `USER_DATA_DIR` and/or `OUTPUTS_DIR` before
launching:

```cmd
set USER_DATA_DIR=C:\Users\YourName\my_metabolomics_run\data
set OUTPUTS_DIR=C:\Users\YourName\my_metabolomics_run\outputs
docker-run.bat
```

## Trying the example datasets

In the wizard:

1. Click **"Load Example (Proteomics)"**. The metabolomics example has not been revalidated end-to-end after wizard changes; lipidomics is not wired into the main targets plan.
2. Scroll down. **Run Pipeline**.
3. When the run finishes, click **Open Report**. Check the configured host output folder (by default the repository's `outputs/` folder).

No file path setup required — the example data is baked into the image.

## Using your own data

1. Copy your input files into `<repo>\user_data\` on Windows.
   - e.g. `user_data\my_run\metab_data.csv`,
     `user_data\my_run\metadata.csv`
2. In the wizard, reference them with the in-container path
   `data/user/my_run/metab_data.csv`.
3. Run.

## Distributing the image without rebuilding

To save a new user the 30-minute first build:

**On a machine where the image is already built:**
```cmd
docker save multiomics-core:latest -o multiomics-core.tar
```
That writes a ~3-5 GB `.tar`. Transfer it to her laptop (USB, cloud
drive, whatever).

**On her laptop:**
```cmd
docker load -i multiomics-core.tar
```
That loads the image into her local Docker. Then `docker-run.bat`
skips the build step and just starts.

For a more permanent solution, the image can be pushed to
[GitHub Container Registry](https://ghcr.io) — out of scope for this
file; ask if you want the GitHub Actions workflow.

## Troubleshooting

- **"Docker daemon not responding"** — Docker Desktop isn't running.
  Start it and wait for "Engine running".
- **"Port 8080 already in use"** — another process has 8080. Stop it or
  edit `docker-run.bat` to use a different host port
  (`-p 8081:8080` then go to <http://localhost:8081>).
- **Wizard loads but Run Pipeline hangs** — check `<repo>\outputs\` for
  partial files and the terminal output for stack traces. The
  container's `outputs/` directory is bind-mounted, so logs persist on
  the host.
