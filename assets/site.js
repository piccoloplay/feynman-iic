// Formulas, figures and the "download everything" button.
(function (ns) {
  "use strict";
  renderMathInElement(document.body, {
    delimiters: [{ left: "$$", right: "$$", display: true }, { left: "$", right: "$", display: false }],
    macros: Object.fromEntries([["p", 1.5], ["k", 1.5], ["l", -1.2], ["q", 1], ["a", 1], ["b", 0]].map(([x, m]) => ["\\s" + x, `{\\mathrlap{\\mkern${m}mu/}${x}}`])),
    trust: (c) => c.command === "\\htmlClass", strict: false, throwOnError: false,
  });
  document.querySelectorAll("[data-figure]").forEach((f) => ns[f.dataset.figure](f));

  // ---- zip (stored, no compression) of every file listed in files.json: the copy contains this same button
  const crcTable = Uint32Array.from({ length: 256 }, (_, n) => { for (let k = 0; k < 8; k++) n = n & 1 ? 0xedb88320 ^ (n >>> 1) : n >>> 1; return n; });
  const crc = (b) => { let c = -1; for (let i = 0; i < b.length; i++) c = crcTable[(c ^ b[i]) & 255] ^ (c >>> 8); return (c ^ -1) >>> 0; };
  function zip(files) {
    const parts = [], central = [], enc = new TextEncoder(), d = new Date();
    const time = (d.getHours() << 11) | (d.getMinutes() << 5) | (d.getSeconds() >> 1), date = ((d.getFullYear() - 1980) << 9) | ((d.getMonth() + 1) << 5) | d.getDate();
    let pos = 0;
    for (const [name, data] of files) {
      const n = enc.encode(name), c = crc(data), head = (sig, extra) => {
        const v = new DataView(new ArrayBuffer(extra ? 46 : 30)); let o = 0;
        const s = (x) => { v.setUint16(o, x, true); o += 2; }, l = (x) => { v.setUint32(o, x, true); o += 4; };
        l(sig); if (extra) s(20); s(20); s(0x0800); s(0); s(time); s(date); l(c); l(data.length); l(data.length); s(n.length); s(0);
        if (extra) { s(0); s(0); s(0); l(0); l(pos); }
        return new Uint8Array(v.buffer);
      };
      central.push(head(0x02014b50, true), n);
      const h = head(0x04034b50, false);
      parts.push(h, n, data); pos += h.length + n.length + data.length;
    }
    const size = central.reduce((a, b) => a + b.length, 0), v = new DataView(new ArrayBuffer(22));
    v.setUint32(0, 0x06054b50, true); v.setUint16(8, files.length, true); v.setUint16(10, files.length, true); v.setUint32(12, size, true); v.setUint32(16, pos, true);
    return new Blob([...parts, ...central, new Uint8Array(v.buffer)], { type: "application/zip" });
  }
  document.querySelectorAll("[data-download]").forEach((b) => b.addEventListener("click", async () => {
    const say = document.querySelector("#" + b.getAttribute("aria-describedby")), m = b.dataset;
    b.disabled = true;
    try {
      say.textContent = m.busy;
      const list = await (await fetch("files.json", { cache: "no-store" })).json();
      const files = await Promise.all(list.map(async (n) => {
        const r = await fetch(n, { cache: "no-store" });
        if (!r.ok) throw new Error(n);
        return ["feynman-iic/" + n, new Uint8Array(await r.arrayBuffer())];
      }));
      files.push(["feynman-iic/.nojekyll", new Uint8Array()]);
      const a = document.createElement("a"), blob = zip(files);
      a.href = URL.createObjectURL(blob); a.download = "feynman-iic.zip"; a.click();
      setTimeout(() => URL.revokeObjectURL(a.href), 60000);
      say.textContent = m.done.replace("{n}", files.length).replace("{mb}", (blob.size / 1e6).toLocaleString(document.documentElement.lang, { maximumFractionDigits: 1 }));
    } catch (e) { say.textContent = m.error; console.error(e); }
    b.disabled = false;
  }));
})(window.IIC = window.IIC || {});
