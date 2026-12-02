"use strict";
globalThis.PocketUI = (() => {
  const escape = (value) =>
    String(value ?? "").replace(
      /[&<>"']/g,
      (x) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" })[x],
    );
  const n = (x, digits = 3) => (Number.isFinite(x) ? x.toFixed(digits) : "—");
  const delta = (x, digits = 3) => (Number.isFinite(x) ? (x > 0 ? "+" : "") + n(x, digits) : "—");
  const pct = (x) => (Number.isFinite(x) ? n(100 * x, 1) + "%" : "—");
  const res = (r) => r.resname + " " + r.resid;
  const panel = (title, body) =>
    '<section class="panel"><h2>' + escape(title) + "</h2>" + body + "</section>";
  const facts = (items) =>
    '<div class="statline">' +
    items
      .map(
        ([value, label]) =>
          "<div><strong>" + escape(value) + "</strong><small>" + escape(label) + "</small></div>",
      )
      .join("") +
    "</div>";
  function select(key, values, current, label) {
    return (
      "<label>" +
      escape(label) +
      ' <select data-key="' +
      escape(key) +
      '" aria-label="' +
      escape(label) +
      '">' +
      values
        .map(
          ([id, name]) =>
            '<option value="' +
            escape(id) +
            '"' +
            (String(id) === String(current) ? " selected" : "") +
            ">" +
            escape(name) +
            "</option>",
        )
        .join("") +
      "</select></label>"
    );
  }
  const action = (key, label, value = "") =>
    '<button type="button" data-action="' +
    escape(key) +
    '" data-value="' +
    escape(value) +
    '">' +
    escape(label) +
    "</button>";
  const pick = (index, r) =>
    '<button class="linkbutton" type="button" data-action="residue" data-value="' +
    index +
    '">' +
    escape(res(r)) +
    "</button>";
  const badge = (value) => '<span class="badge ' + escape(value) + '">' + escape(value) + "</span>";
  const buttons = (key, values, current) =>
    '<div class="view-choices">' +
    values
      .map(
        ([v, label]) =>
          '<button data-key="' +
          escape(key) +
          '" data-value="' +
          escape(v) +
          '" aria-pressed="' +
          (String(current) === String(v)) +
          '">' +
          escape(label) +
          "</button>",
      )
      .join("") +
    "</div>";
  function table(head, rows, caption) {
    const cells = rows.length
      ? rows.map((row) => "<tr>" + row.map((v) => "<td>" + v + "</td>").join("") + "</tr>").join("")
      : '<tr><td colspan="' + head.length + '">No matching observations.</td></tr>';
    return (
      '<div class="scroll" tabindex="0" role="region" aria-label="' +
      escape(caption || head.join(", ")) +
      '"><table><caption class="sr">' +
      escape(caption || head.join(", ")) +
      "</caption><thead><tr>" +
      head.map((v) => '<th scope="col">' + escape(v) + "</th>").join("") +
      "</tr></thead><tbody>" +
      cells +
      "</tbody></table></div>"
    );
  }
  function legend(items) {
    return (
      '<div class="legend">' +
      items
        .map(([text, color]) => '<span><i style="--tone:' + color + '"></i>' + escape(text) + "</span>")
        .join("") +
      "</div>"
    );
  }
  function viewer(state, series = false) {
    const title = series ? "Saved coordinates" : "3PTB · Bovine trypsin / benzamidine";
    return (
      '<section class="viewport"><div class="viewer-top"><strong>' +
      title +
      "</strong>" +
      (series
        ? ""
        : buttons(
            "view",
            [
              ["pocket", "Pocket"],
              ["whole", "Whole protein"],
            ],
            state.view,
          )) +
      '</div><div class="viewer-stage"><canvas id="molecule" tabindex="0" aria-label="Rotatable molecular structure. Drag to rotate or use the arrow keys. The adjacent table gives the measurements."></canvas><span class="view-note">ORTHOGRAPHIC / nm</span></div><div class="viewer-bottom">' +
      legend(
        series
          ? [
              ["Protein Cα", "#78cbd4"],
              ["BEN", "#ffad6f"],
            ]
          : [
              ["Initial", "#78cbd4"],
              ["Final", "#ffad6f"],
              ["Selected atom", "#dceba4"],
            ],
      ) +
      '<div class="orbit-buttons">' +
      action("zoom-out", "Zoom out") +
      action("zoom-in", "Zoom in") +
      action("reset-view", "Reset view") +
      "</div></div>" +
      (series
        ? ""
        : '<div class="viewer-bottom">' +
          buttons(
            "stage",
            [
              ["initial", "Initial"],
              ["overlay", "Overlay"],
              ["final", "Final"],
            ],
            state.stage,
          ) +
          select(
            "fit",
            [
              [0, "Whole-protein fit"],
              [1, "Reference-pocket fit"],
            ],
            state.fit,
            "Alignment",
          ) +
          "</div>") +
      "</section>"
    );
  }
  function trace(series, unit, labels, index = null) {
    const values = series.flatMap((s) => s.values).filter(Number.isFinite);
    if (!values.length) return "<p>No observations.</p>";
    const max = Math.max(...values, Number.EPSILON),
      low = Math.min(0, ...values),
      w = 540,
      h = 155,
      l = 57,
      r = 12,
      t = 15,
      b = 28,
      count = labels.length;
    const X = (i) => l + ((w - l - r) * i) / Math.max(count - 1, 1),
      Y = (v) => t + ((h - t - b) * (max - v)) / (max - low);
    let shapes = "";
    for (let i = 0; i <= 2; i++) {
      const v = low + ((max - low) * i) / 2;
      shapes +=
        '<line x1="' +
        l +
        '" x2="' +
        (w - r) +
        '" y1="' +
        Y(v) +
        '" y2="' +
        Y(v) +
        '" stroke="#35464a"/><text x="' +
        (l - 7) +
        '" y="' +
        (Y(v) + 4) +
        '" text-anchor="end">' +
        n(v, 3) +
        "</text>";
    }
    for (const i of [...new Set([0, Math.floor((count - 1) / 2), count - 1])])
      shapes +=
        '<text y="' + (h - 6) + '" x="' + X(i) + '" text-anchor="middle">' + escape(labels[i]) + "</text>";
    if (index != null)
      shapes +=
        '<line x1="' +
        X(index) +
        '" x2="' +
        X(index) +
        '" y1="' +
        t +
        '" y2="' +
        (h - b) +
        '" stroke="#c6dc92" stroke-dasharray="3 4"/>';
    for (const line of series) {
      const parts = line.values.flatMap((v, i) => (Number.isFinite(v) ? [[X(i), Y(v)]] : []));
      shapes +=
        '<polyline fill="none" stroke="' +
        line.color +
        '" stroke-width="2.4" stroke-linejoin="round" points="' +
        parts.map((p) => p.join(",")).join(" ") +
        '"/>';
      if (count <= 12)
        for (const [x, y] of parts)
          shapes += '<circle cx="' + x + '" cy="' + y + '" r="3.2" fill="' + line.color + '"/>';
    }
    return (
      '<figure class="figure"><svg viewBox="0 0 ' +
      w +
      " " +
      h +
      '" role="img" aria-label="' +
      escape(unit) +
      '"><title>' +
      escape(unit) +
      "</title>" +
      shapes +
      "</svg><figcaption>" +
      legend(series.map((s) => [s.label, s.color])) +
      "</figcaption></figure>"
    );
  }
  function download(name, head, rows) {
    const text =
      [head, ...rows]
        .map((r) => r.map((v) => String(v ?? "").replace(/[\t\r\n]/g, " ")).join("\t"))
        .join("\n") + "\n";
    const url = URL.createObjectURL(new Blob([text], { type: "text/tab-separated-values;charset=utf-8" }));
    const a = document.createElement("a");
    a.href = url;
    a.download = name;
    a.click();
    setTimeout(() => URL.revokeObjectURL(url), 1500);
  }
  return {
    escape,
    n,
    delta,
    pct,
    res,
    panel,
    facts,
    select,
    action,
    pick,
    badge,
    buttons,
    table,
    viewer,
    legend,
    trace,
    download,
  };
})();
