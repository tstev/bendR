# bend() says when it detected a correlation matrix unless `type` is given. Keep the
# tests quiet; the test of that message turns messages back on.
withr::local_options(
  rlib_message_verbosity = "quiet",
  .local_envir = testthat::teardown_env()
)
