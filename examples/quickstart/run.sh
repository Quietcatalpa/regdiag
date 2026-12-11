#!/bin/sh
set -ef

CDPATH= cd "$(dirname "$0")/../.."
fixture=examples/quickstart
request=$(cat "$fixture/request.txt")
# request.txt contains whitespace-separated CLI arguments. Globbing is disabled.
set -- $request

actual=$(mktemp)
trap 'rm -f "$actual"' EXIT
moon run cmd/main -- "$@" > "$actual"
diff -u "$fixture/expected_output.txt" "$actual"
printf '%s\n' 'OK: output matches expected_output.txt'
