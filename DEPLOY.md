# Deploy to Render — step by step

This is a **static site**: plain HTML/CSS/JS, no server, no database, no build.
That means it's free on Render's static tier and there's almost nothing to break.

## What's in this folder

```
deploy/
├── render.yaml          ← Render reads this to set up the site automatically
├── DEPLOY.md            ← this file
└── public/
    ├── index.html       ← the landing page (what visitors see first)
    └── app.html         ← the actual tool (reduce + predict)
```

The landing page has an "Open the tool" button that links to `app.html`.
Share the base URL and people land on the pitch; share `.../app.html` and they
go straight to the tool.

## One-time deploy (about 5 minutes)

1. **Put these files in a GitHub repo.**
   - Make a new repo on GitHub (e.g. `cerapan-matahari`).
   - Upload the contents of this `deploy/` folder so that `render.yaml` sits at
     the repo root and `public/` is a folder beside it.
   - If you use the command line:
     ```
     git init
     git add .
     git commit -m "Cerapan Matahari static site"
     git branch -M main
     git remote add origin https://github.com/YOUR_NAME/cerapan-matahari.git
     git push -u origin main
     ```

2. **Connect Render.**
   - Sign in at https://render.com (free account is fine).
   - Click **New → Blueprint**.
   - Pick your GitHub repo. Render finds `render.yaml` and shows a
     "cerapan-matahari" static site ready to create.
   - Click **Apply**. First deploy takes a minute or two.

3. **Done.** Render gives you a URL like
   `https://cerapan-matahari.onrender.com`. That's the link for your ten names.

## Updating the site later

Every time you push a change to the `main` branch on GitHub, Render redeploys
automatically. No manual step. To change the tool, edit `public/app.html`,
commit, push.

## Custom domain (optional, later)

In the Render dashboard for the site → **Settings → Custom Domains**, add
something like `solar.yourfirm.com` and follow the DNS instructions. Free.

## What this does NOT include (on purpose)

- **No login / accounts.** A static site can't do real auth — there's no server
  to check passwords. Anyone with the link can use it. That's the right call for
  getting it in front of your first users; add real accounts only once someone
  is paying and you know what to gate. When that day comes, the move is a small
  Node server on Render (a different runtime), and the tool code mostly carries
  over.
- **No payment.** Same reason. Validate first, charge second.
- **No usage tracking.** If you want to know whether people actually use it, the
  lightest honest option is a privacy-friendly analytics snippet (e.g. Plausible)
  — ask and it can be added.

## A caution worth repeating

The solar engine ships inside `app.html`, so it runs in the visitor's browser
and is therefore readable by anyone who views source. For a free validation tool
that's fine. Before you charge for it, the engine should move server-side so it
isn't copyable — that's part of the Node-server step, not this one.
