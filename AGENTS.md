## This package

<!-- Insert package-specific content here. use_tidy_agents() will preserve this section when updating the rest of the file. -->

bendR provides methods for "bending" non-positive definite covariance or correlation matrices, often arising from experimental or block-wise estimates, into positive definite ones. It is particularly useful in genetic evaluations and other applications requiring valid covariance matrices derived from empirical data.

### References

- All literature references live in `inst/REFERENCES.bib`. It is the single source for both the help pages and the README; never write a reference out by hand.
- Help pages use Rdpack (`RdMacros: Rdpack` in `DESCRIPTION`):
  - Cite in the text with `\insertCite{key}{bendR}` for "(Author, Year)" or `\insertCite{key;textual}{bendR}` for "Author (Year)".
  - List the cited works with `\insertAllCited{}` under `@references`.
  - `\insertAllCited{}` only lists citations that come before it in the Rd file. In sections that roxygen places before the description, such as `@source`, use `\insertRef{key}{bendR}` instead.
- The README uses pandoc citations: `README.Rmd` sets `bibliography: inst/REFERENCES.bib` and uses pandoc's default citation style.
  - Cite with `[@key]` for "(Author, Year)" or `@key` for "Author (Year)". Pandoc only lists works that are cited in the text.
  - The reference list is generated at `<div id="refs"></div>` under `## References`.
- After changing `README.Rmd` or `inst/REFERENCES.bib`, rebuild the README with `devtools::build_readme()`, and re-document with `devtools::document()` if help pages cite the changed entries.
- `inst/CITATION` is for citing bendR itself (`citation("bendR")`), which the README prints in its Citation section. It is separate from `inst/REFERENCES.bib`.

## Package development

### Key commands

(All these functions have been optimised for agentic use, so they can be called directly without other arguments.)

```R
# Executing code
devtools::load_all()
code

# Tests
devtools::test() # all tests
devtools::test(filter = "^{name}") # tests for files starting with {name}
devtools::test_active_file("R/{name}.R") # tests for R/{name}.R
devtools::test_active_file("R/{name}.R", desc = 'blah') # single test with exact description "blah" (no regexp)

# Test coverage
devtools::test_coverage() # all files
devtools::test_coverage_active_file("R/{name}.R") # coverage for R/{name}.R from tests in tests/testthat/test-{name}.R

# Documentation
devtools::document() # redocument package
pkgdown::check_pkgdown() # check website

# Spelling
spelling::spell_check_package() # check spelling
spelling::update_wordlist() # add the remaining words to inst/WORDLIST

# Run complete R CMD check
devtools::check()
```

### Running R

There are three possible ways to run code, listed in rough order of desirability:

- If you're running inside Posit Assistant or otherwise have an
  `executeCode()` tool available, use it to run code in a session that the
  user can also interact with.

- Otherwise, if an R REPL (e.g. `mcp__r__repl` or `btw::run_r`) is
  available, use that. Note that `mcp__r__repl` uses a sandbox that blocks
  network requests and reads/writes outside of the current directory.

- Otherwise, use `Rscript -e "code"`. On Windows, `Rscript -e` can segfault on
  multiline or complex code; in that case, write it to a temporary `.R` file
  and run `Rscript path/to/file.R`.

### Code style

- Follow the tidyverse style guide
- Always run `air format .` after generating code. (air is bundled with Positron so look there if you can't otherwise find it.)
- Use the base pipe operator (`|>`), not the magrittr pipe (`%>%`).
- Use `\() ...` for single-line anonymous functions. For all other cases, use `function() {...}`.

### Test style

- Tests for `R/{name}.R` go in `tests/testthat/test-{name}.R`.
- All new code should have an accompanying test.
- If there are existing tests, place new tests next to similar existing tests.
- Strive to keep your tests minimal with few comments.
- Never put code in a `test-{name}.R` file outside of a `test_that()` block. Instead, use `tests/testthat/helper.R` or `tests/testthat/helper-{name}.R`.
- Avoid `expect_true()` and `expect_false()` in favour of a specific expectation with a better failure message. A few expectations in newer releases that you might not know about are `expect_all_true()`, `expect_all_equal()`, and `expect_r6_class()`.
- When testing errors and warnings:
  - Only use `expect_error()` or `expect_warning()` if the error or warning has a known class.
  - Generally, prefer `expect_snapshot(error = TRUE)` for errors and `expect_snapshot()` for warnings because these allow the user to review the full text of the output.
- Avoid the `.package` argument to `local_mocked_bindings()`; this modifies the namespace of another package, which is not good practice. Instead create a mockable version of the function in the current package. See `?local_mocked_bindings` for more details.

### Documentation

- Every user-facing function should be exported and have roxygen2 documentation.
- Internal functions should not have roxygen documentation.
- Wrap roxygen2 comments to 80 characters.
- Whenever you add a new (non-internal) documentation topic, also add the topic to `_pkgdown.yml`.
- Always re-document the package after changing a roxygen2 comment.
- Use `pkgdown::check_pkgdown()` to check that all topics are included in the reference index.

### Spelling

- Check spelling with `spelling::spell_check_package()`, unless a spelling test already runs it in `devtools::test()`.
- Fix misspellings in the source, then add the remaining words with `spelling::update_wordlist()`.
- Never edit `inst/WORDLIST` by hand; also resolve merge conflicts in it with `spelling::update_wordlist()`.

### `NEWS.md`

- Before the first release, `NEWS.md` has a single "Initial version" bullet; don't add bullets for changes. The rules below apply from the first release on.
- Every user-facing change should be given a bullet in `NEWS.md`.
- Changes that shouldn't get a bullet:
    - Small documentation changes.
    - Internal refactorings.
    - Fixes to bugs introduced in the current dev version.
- Each bullet should briefly describe the change to the end user and mention the related issue in parentheses.
- A bullet can consist of multiple sentences but should not contain any newlines (i.e. DO NOT line wrap).
- If the change is related to a function, put the name of the function early in the bullet.
- If the change is related to an issue, include the issue number in parentheses.
- Only include a GitHub username if the PR was created by someone who isn't an author.
- Order bullets alphabetically by function name. Put all bullets that don't mention function names at the beginning.

## Specialised skills

- Do you need to deprecate a function or argument? Read `usethis::learn_tidy_skill("deprecate")`.
- Are you adding input checking to an existing function or writing a new exported function? Read `usethis::learn_tidy_skill("arg-checking")`.
- Are you creating a new package? Read `usethis::learn_tidy_skill("package-setup")`.

## Git

- If the user asks you to commit, use markdown in the commit message, and don't line wrap.
- If the commit fixes an issue, include `Fixes #num.` on its own line.
- Only push when the user explicitly requests it.

## Writing

- Use sentence case for headings.
- Use British English (en-GB), with -ise spellings: summarise, analyse, organise.

### Proofreading

If the user asks you to proofread a file, act as an expert proofreader and editor with a deep understanding of clear, engaging, and well-structured writing.

Work paragraph by paragraph, always starting by making a TODO list that includes individual items for each top-level section.

Fix spelling, grammar, and other minor problems without asking the user. Label any unclear, confusing, or ambiguous sentences with a FIXME comment.

Only report what you have changed.
