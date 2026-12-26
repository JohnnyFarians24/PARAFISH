# Security

## Reporting a vulnerability

Please do not open a public issue with the details. Use **Report a vulnerability** in this
repository's *Security* tab. If the button is not there, open an issue that only asks for a
private contact. Say which version or commit you used and how to reproduce the problem.

Fixes go to the newest version; older tags are not patched.

## Where PARAFISH is meant to run

On a person's own computer, or on a laboratory server that only the group can reach.

**The interface has no login of its own**, so by default it opens only on the machine it runs on.
For other computers, use the HTTPS proxy, which asks each person for a name and a password
([docs/admin/https_and_backups.md](docs/admin/https_and_backups.md)), or an SSH tunnel
(`ssh -L 8050:localhost:8050 <user>@<server>`). `PARAFISH_BIND=0.0.0.0` opens it to the whole
network without a login: do not use it on a shared network.

Everyone who logs in can see every project, start and cancel runs, and download results. The
login does not block repeated guesses. Keep the server inside the laboratory network or a VPN.

## What the application enforces

- **Paths from the browser** (`core/path_guard.py`). The page keeps its state in the browser
  and sends it back with each action, so any path in it may have been forged. Before a callback
  runs, every path must lie in the runs, the projects, the data folders of
  `PARAFISH_DATA_ROOTS` or a configured reference, with links followed. Another path is
  replaced by one that cannot exist, and the original is written to the server's log.
- **Login** (with the proxy). Nothing is served before it, and a request that changes something is
  refused if it comes from another site. The proxy keeps only a hash of each password, and the
  application is told the person's name and never sees the password.
- **Uploads.** Names are reduced to one component; hidden names, names starting with `-` and
  control characters are refused. Only plain files are read from an archive, never links. An
  archive that would not fit in the memory (or on the disk) is refused before it is unpacked.
- **Downloads.** Only files inside a run are served. A run's ZIP holds that run's files only.
- **Commands.** External programs are started with a list of arguments, never through a shell;
  `tests/test_security.py` fails if that changes.
- **Container.** The image runs as an unprivileged user. The reads and the downloaded
  references are mounted read-only; only the runs, the taxdump and the reference packages are
  writable (indexes are built beside the last two). The Flask development server and its
  debugger are not used in it.

## Known vulnerabilities in the dependencies

- **Python packages:** the `security` workflow runs `scripts/audit_dependencies.sh`
  (pip-audit) when the locks change and every week. The ones accepted for now, and why, are
  in `.github/pip-audit-ignore.txt`; any other fails the workflow.
- **The image:** the `docker-validation` workflow scans it with Trivy, when the image changes
  and every week, and puts the result in the job summary. A critical vulnerability that has a
  fix fails it. Debian's fixes enter when the image is built, so an old image does not get them:
  rebuild it (`docker compose build --no-cache`).
