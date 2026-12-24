# Runbook · Driving Colab over CDP, and connecting Google Drive

How to open a notebook on Colab, get past every dialog, and mount Drive, when the
browser is Edge started with `--remote-debugging-port=9222` and driven over CDP
(the Claude-in-Chrome extension is **not** installed in that Edge).

Written 2026-12-25 after RUNG-43, where three separate wrong assumptions cost a
round trip each. Every "gotcha" below is a mistake that actually happened.

---

## 0. Prerequisites

Edge must already be running from the CDP profile with the user signed in.
**Never relaunch Edge with a fresh profile** — that destroys the logins. See
`[[verify-before-destructive-setup]]`.

```bash
python cdp.py list          # should show the Colab tab
```

---

## 1. Open the notebook in a NEW tab

Never navigate over a tab that already holds work.

```python
tgt = cdp.http("/json/new?" + URL, method="PUT")   # PUT, not GET
```

`URL` = `https://colab.research.google.com/github/<owner>/<repo>/blob/main/notebooks/<nb>.ipynb`

Wait until `document.querySelectorAll('.cell').length` reaches the expected count.

---

## 2. The dialog sequence (in order)

Colab shows these one after another. Each one **silently swallows the run click**
that triggered it — the cell does not start until the dialog is answered.

| # | Dialog | Button to click |
|---|--------|-----------------|
| 1 | "Warning: This notebook was not authored by Google" | `Run anyway` |
| 2 | "Permit this notebook to access your Google Drive files?" | `Connect to Google Drive` |
| 3 | Google OAuth, in a **separate page target** | `Continue` |

### Clicking them

Colab uses Material Web Components. A selector that only looks at `button` finds
nothing.

```javascript
(() => {
  const want = ['Run anyway', 'Connect to Google Drive', 'Allow', 'Continue'];
  const btns = [...document.querySelectorAll(
      'md-filled-button,md-text-button,button,[role=button]')];
  for (const w of want) {
    const b = btns.find(e => (e.textContent||'').replace(/\s+/g,' ').trim() === w);
    if (b) { b.click(); return w; }
  }
  return '';
})()
```

Run this on a **loop** while polling, not once — dialogs 2 and 3 appear seconds
to minutes after the run starts.

---

## 3. The OAuth pages

After `Connect to Google Drive`, Google opens one page target per click at:

```
https://accounts.google.com/signin/oauth/id?authuser=0&part=...
```

It reads *"You're signing back in to Google Drive for desktop — <account>"* with
`Cancel` / `Continue`. Click `Continue`; it advances to
`/signin/oauth/v3/consent` and the page then closes itself.

```python
targets = [t for t in cdp.http('/json/list')
           if t.get('type') == 'page' and 'accounts.google.com' in t.get('url','')]
```

A `ConnectionAbortedError` on the next call to that target means the page closed
— that is **success**, not a failure.

---

## 4. Verify the mount — do not assume

Cell 1 must print:

```
[work ] /content/drive/MyDrive/... | drive: True
```

`drive: False` means it fell back to local disk and checkpoints will die with the
runtime.

---

## Gotchas (each of these cost a round trip)

1. **`.cell[0]` is the markdown cell.** Code cells start at index **1**. There is
   one `colab-run-button` per cell *including* markdown, so a global button index
   is off by one against the code cells.

2. **A swallowed click looks exactly like a running cell.** `colab-run-button`
   `.click()` returns normally even when a modal eats it. Always confirm the cell
   actually started before reporting it as running.

3. **Do not detect "busy" with `[aria-label*="Interrupt"]`.** Colab does not use
   that label; it reads as idle while the cell is plainly executing. Poll the
   cell's own `innerText` for a sentinel the cell prints itself
   (`CELL1_OK`, …), and read `document.body.innerText.match(/Executing \([^)]*\)/)`
   for status.

4. **Scan for OAuth pages repeatedly.** They appear after a delay; a single scan
   right after the click finds nothing.

5. **`drive.mount()` can fail anyway** with `ValueError: mount failed`, even with
   consent granted (seen 2026-12-24 twice, and 2026-12-25). Always keep a
   best-effort mount with a loud local fallback — being unable to *start* is worse
   than being unable to *resume*.

6. **Editing the notebook on GitHub does not update an already-open Colab
   session.** Reload the tab, or the session keeps running the old code.

7. **A screenshot is the tiebreaker.** Every time a text probe and a screenshot
   disagreed, the screenshot was right.

---

## Fastest reliable path

If a single cell will not start, click **`Run all`** instead of chasing one
cell's button. Well-written cells are cheap to re-run: a checkpointed fetch cell
skips everything already on disk, so `Run all` costs almost nothing and reliably
reaches the last cell.
