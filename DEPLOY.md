# Deploy to Render

The app is a single Flask process. Gunicorn serves it on Render; there is no
separate frontend server. `static/ketcher` is self-hosted, so the drawing editor
ships with the app.

## 1. Push the project to GitHub

From the project root (PowerShell):

```powershell
git init
git add .
git commit -m "Deploy-ready: gunicorn + Render config"
git branch -M main
git remote add origin https://github.com/<your-user>/<your-repo>.git
git push -u origin main
```

Before pushing, confirm the required files are tracked:

```powershell
git ls-files templates static/ketcher library.db chemotype.py requirements.txt render.yaml
```

You should see the templates, the Ketcher bundle (`static/ketcher/index.html`
and its `assets/`), `library.db`, `chemotype.py`, `requirements.txt` and
`render.yaml`. `ketcher-app/node_modules/` and `*.bak*` files are ignored.

## 2. Create the Render web service

**Option A — Blueprint (recommended, uses `render.yaml`)**

1. Sign in at <https://dashboard.render.com> with GitHub.
2. **New → Blueprint**, connect the repo, select the branch, **Apply**.
3. Render creates the `molecule-intelligence` web service with:
   - Runtime: Python, `PYTHON_VERSION=3.12.3`
   - Build: `pip install -r requirements.txt`
   - Start: `gunicorn app:app --workers 1 --threads 8 --timeout 120`
   - Health check: `/health`
   - Plan: `free` (see the always-on note below)

**Option B — Manual web service**

1. **New → Web Service**, connect the repo.
2. Language **Python 3**; build command `pip install -r requirements.txt`.
3. Start command `gunicorn app:app --workers 1 --threads 8 --timeout 120`.
4. Add env var `PYTHON_VERSION=3.12.3`.
5. Health check path `/health`; choose the **Free** instance.

> **Free plan behavior:** the service sleeps after 15 minutes with no traffic.
> The next visit triggers a cold start (~1 minute). Free instances get 750
> instance hours per month, which covers 24/7 (about 730 h) if kept awake.
> To keep it warm for free, create a monitor at <https://uptimerobot.com> (or
> cron-job.org) that requests `https://<name>.onrender.com/health` every
> 5 minutes. For a service that never sleeps without a pinger, change `plan`
> in `render.yaml` to `0.5c-512mb` (paid, about $7/month).

`gunicorn.conf.py` binds Gunicorn to `0.0.0.0:$PORT` (Render assigns `PORT`),
so no `--bind` flag is needed in the start command. Gunicorn automatically loads
`gunicorn.conf.py` from the working directory, and Render starts the app from
the repo root, so the file is picked up without an extra `--config` flag.

## 3. Check that it works

Replace `<name>` with your Render service name.

```powershell
curl https://<name>.onrender.com/health
# {"compounds":5773,"status":"ok"}
```

Then open `https://<name>.onrender.com/` and verify:

1. The home page loads.
2. The Ketcher editor appears (toolbar + canvas). If it is blank, confirm
   `static/ketcher/` was pushed and check the Render logs for 404s.
3. Paste `CC(=O)Oc1ccccc1C(=O)O` and click **Analyze compound** — properties,
   Lipinski, ADMET and similar compounds should appear.
4. Switch to **Substructure search**, enter `c1ccccc1`, submit — containing
   molecules should appear with highlighted fragments.
5. Open a compound's **Details** link — the property table and Molfile
   download should work.

First boot takes a little longer because the library is parsed and warmed at
startup (the logs show `[startup] library warmed: 5773 compounds`). After that,
the first visitor is served immediately.

## Notes

- The filesystem is ephemeral: PubChem names cached into `library.db` at runtime
  are lost on redeploy/restart. The bundled database itself is always restored
  from the repo, so searches keep working.
- Local development still uses `run_server.py` / `start_server.ps1` (waitress).
  Gunicorn is Linux-only and is used only on Render.
