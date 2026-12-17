<!-- Thank you for contributing! Fill in what applies and delete the rest. -->

## What this changes

<!-- One or two sentences. For a new rheology: its name and what it models. -->

## Reference

<!-- Paper(s) the equations and parameters come from (authors, year, journal, DOI),
     or "none" for code changes. -->

## Result

<!-- A screenshot of the model running (drag an image here), with the settings used:
     click "Copy link" on the map and paste the link. -->

## Checklist

- [ ] `node --test tests/` passes (it also runs automatically on this pull request)
- [ ] A new rheology is one file in `src/rheology/`, started from `_template.js`,
      with one line added to `src/rheology/index.js`
- [ ] Parameters have units, ranges and labels; the file header explains the equations
- [ ] New behaviour has a test in `tests/`
