/*
 * Security audit Finding 2 (HIGH): DOM-based XSS via unescaped innerHTML.
 *
 * Several places in this app build HTML strings by interpolating text that
 * either came directly from the user (a pasted gene ID, a form field) or
 * was echoed back by the server on the user's behalf (a validation error,
 * a job-failure message), then assign the result to element.innerHTML.
 * If that text contains HTML/JS, the browser executes it in the app's
 * origin. escapeHtml() neutralizes the five characters that matter for
 * HTML parsing before any such value is interpolated into a template
 * literal destined for innerHTML.
 *
 * Usage: `<span>${escapeHtml(someUserString)}</span>` -- never
 * `<span>${someUserString}</span>` for anything that isn't a fixed,
 * hardcoded literal in this file.
 */
function escapeHtml(value) {
  return String(value)
    .replace(/&/g, "&amp;")
    .replace(/</g, "&lt;")
    .replace(/>/g, "&gt;")
    .replace(/"/g, "&quot;")
    .replace(/'/g, "&#39;");
}
