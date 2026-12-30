# Deploy the web demo on Vercel

The page is static: no build, no server, no keys. The free Hobby plan is enough for a personal,
non-commercial project. Deployed at https://digital-pathology-trop2.vercel.app.

2. On Vercel, choose **Add New > Project** and import the repository.
3. Set these before you press Deploy:

   | Setting | Value |
   |---|---|
   | Framework Preset | Other |
   | Root Directory | `web` |
   | Build Command | leave empty |
   | Output Directory | leave empty |
   | Environment Variables | none |

4. Press **Deploy**.

## Check it

- [ ] The banner says that every patient is simulated.
- [ ] Choosing "The score means nothing" and then "Find the best-looking cut-off" moves the slider.
- [ ] "Lock the cut-off and run trial B" shows new curves and a one-line verdict.
- [ ] "Run 200 more trials" fills a histogram within a few seconds.
- [ ] "Hide one from me" hides the truth, and "Reveal" appears after you lock.
- [ ] It reads well on a phone, and the browser console shows no errors.

The security policy in `web/vercel.json` allows only this site's own files. An analytics script or an
outside font would be blocked until you change it.
