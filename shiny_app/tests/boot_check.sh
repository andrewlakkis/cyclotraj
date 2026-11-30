#!/usr/bin/env bash
# Boot check: starts the app, waits for HTTP 200, checks the page HTML
# (lang="en", no placeholder GitHub link, tab order), then stops it.
# Run from the repository root:  bash shiny_app/tests/boot_check.sh
PORT="${PORT:-8765}"
LOG="${TMPDIR:-/tmp}/cyclotraj_boot_$$.log"
PAGE="${TMPDIR:-/tmp}/cyclotraj_page_$$.html"
Rscript -e "shiny::runApp('shiny_app', port=${PORT}, launch.browser=FALSE)" > "$LOG" 2>&1 &
PID=$!
code=000
for i in $(seq 1 60); do
  code=$(curl -s -o /dev/null -w '%{http_code}' "http://127.0.0.1:${PORT}" || true)
  [ "$code" = "200" ] && break
  sleep 1
done
fail=""
if [ "$code" = "200" ]; then
  curl -s "http://127.0.0.1:${PORT}" > "$PAGE"
  n_lang=$(grep -c 'lang="en"' "$PAGE")
  [ "$n_lang" -ge 1 ] || fail="$fail page has no lang=\"en\";"
  if grep -q 'href="https://github.com/"' "$PAGE"; then fail="$fail placeholder GitHub link present;"; fi
  order=$(grep -o 'data-value="\(overview\|figure3\|explore\|across\|summary\|data\|export\|about\)"' "$PAGE" \
          | sed 's/data-value=//; s/"//g' | awk '!seen[$0]++' | tr '\n' ' ')
  [ "$order" = "overview figure3 explore across summary data export about " ] || fail="$fail tab order is '$order';"
fi
kill "$PID" 2>/dev/null; wait "$PID" 2>/dev/null
if [ "$code" = "200" ]; then
  if grep -qi "^Error\|Warning: Error" "$LOG"; then echo "Boot log has errors:"; cat "$LOG"; exit 1; fi
  if [ -n "$fail" ]; then echo "page checks failed:$fail"; exit 1; fi
  echo "boot ok (HTTP 200; lang=\"en\" x${n_lang}; no placeholder link; tab order ok)"
  rm -f "$LOG" "$PAGE"; exit 0
fi
echo "boot failed (last HTTP code $code)"; cat "$LOG"; exit 1
