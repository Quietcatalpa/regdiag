#!/bin/sh
set -ef

CDPATH= cd "$(dirname "$0")/../.."
fixture=examples/quickstart
cr=$(printf '\r')

normalize_newlines() {
    while IFS= read -r line; do
        printf '%s\n' "${line%"$cr"}"
    done
    # Preserve a final line without a newline.
    printf '%s' "$line"
}

request=$(normalize_newlines < "$fixture/request.txt")
# request.txt contains whitespace-separated CLI arguments. Globbing is disabled.
set -- $request

output_dir=$(mktemp -d)
expected=$output_dir/expected_output.txt
actual=$output_dir/actual_output.txt
raw=$output_dir/stdout
trap 'rm -f "$expected" "$actual" "$raw"; rmdir "$output_dir"' EXIT
moon run cmd/main -- "$@" > "$raw"
normalize_newlines < "$fixture/expected_output.txt" > "$expected"
normalize_newlines < "$raw" > "$actual"
diff -u "$expected" "$actual"
printf '%s\n' 'OK: output matches expected_output.txt'
