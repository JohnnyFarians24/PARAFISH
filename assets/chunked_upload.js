// Plan 3.5: upload FASTQ files in 8 MB parts that resume where they stopped
// (server side: core/chunked_upload.py). Choosing the same files again after an
// interruption continues from the last part the server has, instead of starting over.
(function () {
  "use strict";
  var CHUNK = 8 * 1024 * 1024;

  function batchId(files) {
    // The same files give the same id, so a second try finds the parts already sent.
    var text = Array.prototype.map.call(files, function (f) {
      return f.name + ":" + f.size + ":" + f.lastModified;
    }).sort().join("|");
    var h1 = 0x811c9dc5, h2 = 0x01000193;
    for (var i = 0; i < text.length; i++) {
      var c = text.charCodeAt(i);
      h1 = Math.imul(h1 ^ c, 16777619) >>> 0;
      h2 = Math.imul(h2 ^ c, 2246822519) >>> 0;
    }
    return "u" + h1.toString(16) + h2.toString(16) + files.length;
  }

  function show(text, bad) {
    var box = document.getElementById("chunked-upload-progress");
    if (box) {
      box.textContent = text;
      box.style.color = bad ? "var(--danger, #b42318)" : "";
    }
  }

  function query(batch, file, extra) {
    var q = "batch=" + encodeURIComponent(batch) + "&name=" + encodeURIComponent(file.name);
    return q + (extra || "");
  }

  async function received(batch, file) {
    var response = await fetch("/upload/received?" + query(batch, file));
    var body = await response.json();
    if (!response.ok) throw new Error(body.error || response.statusText);
    return body.received;
  }

  async function sendFile(batch, file, done, total) {
    var offset = await received(batch, file);
    var tries = 0;
    while (offset < file.size) {
      var part = file.slice(offset, Math.min(offset + CHUNK, file.size));
      try {
        var response = await fetch(
          "/upload/part?" + query(batch, file, "&offset=" + offset + "&total=" + file.size),
          { method: "POST", body: part, headers: { "Content-Type": "application/octet-stream" } }
        );
        var body = await response.json();
        if (!response.ok) throw new Error(body.error || response.statusText);
        offset = body.received;
        tries = 0;
      } catch (error) {
        if (++tries > 5) throw error;
        show("Connection problem, retrying (" + tries + "/5)…", true);
        await new Promise(function (r) { setTimeout(r, 2000 * tries); });
        offset = await received(batch, file);
      }
      var sent = done + offset;
      show(file.name + ": " + Math.round((100 * sent) / Math.max(total, 1)) + "% of " + (total / 1048576).toFixed(0) + " MB");
    }
    return file.size;
  }

  // Dash has no file <input>; one is placed in the page's slot whenever the slot is drawn.
  function placeInput() {
    var slot = document.getElementById("chunked-upload-slot");
    if (!slot || slot.querySelector("input")) return;
    var input = document.createElement("input");
    input.type = "file";
    input.id = "chunked-upload-input";
    input.multiple = true;
    input.accept = ".fastq,.fq,.gz,.zip";
    slot.appendChild(input);
  }
  new MutationObserver(placeInput).observe(document.documentElement, { childList: true, subtree: true });
  document.addEventListener("DOMContentLoaded", placeInput);

  document.addEventListener("change", async function (event) {
    var input = event.target;
    if (!input || input.id !== "chunked-upload-input" || !input.files || !input.files.length) return;
    var files = Array.prototype.slice.call(input.files);
    var batch = batchId(files);
    var total = files.reduce(function (sum, f) { return sum + f.size; }, 0);
    var done = 0;
    try {
      for (var i = 0; i < files.length; i++) {
        done += await sendFile(batch, files[i], done, total);
      }
      show("Sent: " + files.length + " file(s), " + (total / 1048576).toFixed(0) + " MB.");
      if (window.dash_clientside && window.dash_clientside.set_props) {
        window.dash_clientside.set_props("store-chunked-upload", {
          data: { batch: batch, files: files.map(function (f) { return f.name; }), at: Date.now() },
        });
      }
    } catch (error) {
      show("Upload stopped: " + error.message + ". Choose the same files again to continue from where it stopped.", true);
    }
    input.value = "";
  });
})();
