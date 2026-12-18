fake_cli <- function(...) {
  record <- tempfile("fake_cli_record_")
  bin <- tempfile("fake_cli_")
  writeLines(c(
    "#!/bin/sh",
    sprintf('echo "$@" > "%s.args"', record),
    sprintf('ls -A > "%s.ls"', record),
    sprintf('pwd > "%s.pwd"', record),
    ...
  ), bin)
  Sys.chmod(bin, "0755")
  list(bin = bin, record = function(what) readLines(paste0(record, ".", what), warn = FALSE))
}

test_that("gemini_cli sends the prompt on stdin in an empty folder and returns the JSON response", {
  skip_on_os("windows")
  cli <- fake_cli(
    'cat > "$(dirname "$0")/$(basename "$0").stdin"',
    "echo '{\"response\": \"Fibroblast\", \"stats\": {}}'"
  )
  out <- call_llm("Markers: Col1a1, Dcn", provider = "gemini_cli", model = "gemini-test",
                  system_prompt = "Answer briefly.", api_url = cli$bin)
  expect_identical(out, "Fibroblast")
  expect_identical(cli$record("args"), "--output-format json --model gemini-test")
  expect_identical(readLines(paste0(cli$bin, ".stdin")), c("Answer briefly.", "", "Markers: Col1a1, Dcn"))
  expect_identical(cli$record("ls"), character(0))
  expect_false(identical(cli$record("pwd"), getwd()))
})

test_that("gemini_cli reports the CLI's error message", {
  skip_on_os("windows")
  cli <- fake_cli(
    "cat > /dev/null",
    "echo '{\"error\": {\"type\": \"ApiError\", \"message\": \"Quota exceeded for this account\"}}'",
    "exit 1"
  )
  expect_error(call_llm("x", provider = "gemini_cli", api_url = cli$bin), "Quota exceeded for this account")

  crash <- fake_cli("cat > /dev/null", "echo 'not json'", "echo 'login required' >&2", "exit 2")
  expect_error(call_llm("x", provider = "gemini_cli", api_url = crash$bin), "exit status 2.*login required")
})

test_that("codex_cli reads the answer file and reports a failed run", {
  skip_on_os("windows")
  cli <- fake_cli(
    "cat > /dev/null",
    'while [ $# -gt 0 ]; do if [ "$1" = "-o" ]; then answer="$2"; fi; shift; done',
    'echo "Cardiomyocyte" > "$answer"'
  )
  out <- call_llm("x", provider = "codex_cli", model = "gpt-test", params = c("-c", "model_reasoning_effort=low"),
                  api_url = cli$bin)
  expect_identical(out, "Cardiomyocyte")
  expect_match(cli$record("args"), "^exec --skip-git-repo-check -s read-only -o \\S+ -m gpt-test -c model_reasoning_effort=low$")

  failing <- fake_cli("cat > /dev/null", "echo 'not logged in' >&2", "exit 3")
  expect_error(call_llm("x", provider = "codex_cli", api_url = failing$bin), "exit status 3.*not logged in")
})

test_that("claude_cli passes the model, system prompt and extra arguments", {
  skip_on_os("windows")
  cli <- fake_cli("cat > /dev/null", "echo 'Endothelial cell'")
  out <- call_llm("x", provider = "claude_cli", model = "sonnet", system_prompt = "Answer briefly.",
                  params = c("--effort", "high"), api_url = cli$bin)
  expect_identical(out, "Endothelial cell")
  expect_identical(cli$record("args"),
                   "-p --output-format text --no-session-persistence --model sonnet --append-system-prompt Answer briefly. --effort high")
})

test_that("a missing CLI binary or unknown provider gives a clear error", {
  expect_error(call_llm("x", provider = "gemini_cli", api_url = file.path(tempdir(), "no_such_gemini")),
               "CLI binary not found")
  expect_error(call_llm("x", provider = "grok_cli"), "gemini_cli")
})
