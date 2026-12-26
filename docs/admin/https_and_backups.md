# HTTPS, login and backups (for whoever looks after the server)

The interface has no login of its own and, as installed, opens only on the server itself. This
page puts a proxy (Caddy) in front of it, which gives **HTTPS** and asks each person for a **name
and a password**. Commands are run in the PARAFISH folder (`~/parafish`), by the user who
installed it.

## 1. Choose the address

`PARAFISH_SITE` is what people will write in the browser, without `https://`: a name
(`parafish.bio.example.pt`, asked from the network administrators) or the server's IP address. It
must be exactly that name or address: the proxy answers to no other.

## 2. Choose the certificate

| | `PARAFISH_TLS` | What people see |
|---|---|---|
| **From the university** (best). Ask the IT services for a certificate for the name above, and put it in `data/proxy/certs/` | `/etc/parafish/certs/cert.pem /etc/parafish/certs/key.pem` | Nothing: it opens |
| **Made by the proxy.** Needs nobody, works with an IP address | `internal` | A warning in each browser, until the proxy's certificate is installed (below) |
| **Let's Encrypt**, only if the name is public and ports 80 and 443 can be reached from the internet | an e-mail address | Nothing: it opens |

`cert.pem` must hold the whole chain. Both files must be readable by the user who installed PARAFISH,
and `key.pem` by nobody else (`chmod 600 data/proxy/certs/key.pem`).

## 3. Turn it on

In `.env`:

```
COMPOSE_FILE=docker-compose.yml:docker-compose.https.yml
PARAFISH_SITE=parafish.bio.example.pt
PARAFISH_TLS=internal
PARAFISH_UID=1000
PARAFISH_GID=1000
```

`PARAFISH_UID` and `PARAFISH_GID` are the numbers that `id -u` and `id -g` print. With
`COMPOSE_FILE` there, every `docker compose` command of the guide includes the proxy. If ports 443
and 80 are taken on that machine, set `PARAFISH_HTTPS_PORT` and `PARAFISH_HTTP_PORT` (for example
8443 and 8080); the address then ends in `:8443`.

Add the first person (this also creates the proxy's folder, so do it before starting):

```bash
scripts/proxy_user.sh add filipe        # asks for the password twice, without showing it
docker compose up -d
```

Open `https://<PARAFISH_SITE>`. The browser asks for the name and the password.

Check from **another** computer that `http://<server address>:8050` does **not** open. If it does,
`.env` has `PARAFISH_BIND=0.0.0.0`: remove that line and run `docker compose up -d`.

### The browser's warning, with `internal`

The certificate that signs the others is `data/proxy/data/caddy/pki/authorities/local/root.crt`.
Installed as a trusted authority on each person's computer, the warning goes away (Windows:
double-click, *Install certificate*, *Local machine*, *Trusted Root Certification Authorities*;
Firefox has its own list in *Settings, Certificates*). Copy it from the server yourself, and never
hand out the `.key` file beside it: with it anyone could imitate any site to those computers.

## 4. People

```bash
scripts/proxy_user.sh add ana           # also changes the password of someone already there
scripts/proxy_user.sh remove ana
scripts/proxy_user.sh list
```

One name per person, not one for the group: `docker compose logs parafish` then shows who did
what. Only a hash of each password is kept. Removing someone takes effect at once.

**What the login does not do.** Everyone who logs in sees every project and can cancel or change
any run. It does not block repeated guesses, so passwords have at least 12 characters, and the
server should stay inside the university network or its VPN. To log out, close the browser.

## 5. Backups

Everything worth keeping is in three places:

| What | Where |
|---|---|
| Runs, projects and the queue | `HOST_RUNS_DIR` |
| Settings | `~/parafish/.env` |
| People and certificates | `HOST_PROXY_DIR` (`data/proxy`) |

The references can be downloaded again and the reads are not PARAFISH's. To copy to another disk
(not another folder of the same one):

```bash
rsync -a /data/parafish_runs/ /backup/parafish/runs/
rsync -a ~/parafish/.env ~/parafish/data/proxy /backup/parafish/
```

`rsync` without `--delete` keeps in the copy what was deleted on the server. A run being written
during the copy is completed by the next one. For a copy every night, put the two lines in a
script and add it with `crontab -e`:

```
30 3 * * *  /home/<user>/backup_parafish.sh
```

**To restore**, stop (`docker compose down`), copy the folders back to the same places, and start
(`docker compose up -d`). Try it once, with a run you know, before you need it: a backup nobody
has restored is not yet a backup.

## 6. When it does not work

| What you see | Why, and what to do |
|---|---|
| `set PARAFISH_SITE in .env ...` | The line is missing in `.env` |
| The proxy restarts all the time | `docker compose logs proxy`. `users: no such file`: add a person first. `permission denied`: `PARAFISH_UID` is not your `id -u` |
| `address already in use` | Another program has ports 80 or 443: see step 3 |
| The browser cannot connect or says the certificate is invalid for this address | The address written is not exactly `PARAFISH_SITE` |
| The password is asked again and again | The name or the password is wrong: `scripts/proxy_user.sh list`, then `add` to set a new one |
| `502` after the login | The interface is starting or stopped: `docker compose logs parafish` |
