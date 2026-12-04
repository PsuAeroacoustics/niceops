// NICEOPS assistant UI: results first (map, numbers, flight profile), the conversation beside them.
"use strict";

const $ = (s) => document.querySelector(s);
const state = {
  sid: null, source: null, runs: [], byId: {}, scenario: null, scenarioPlaces: null,
  view: { mode: "single", a: null, b: null, metric: "sel" }, mapLayers: [], placesLayer: null, renderSeq: 0,
};

// ---------- helpers ----------
async function api(path, opts = {}) {
  const r = await fetch(path, { headers: { "Content-Type": "application/json" }, ...opts });
  const body = await r.json().catch(() => ({}));
  if (!r.ok) throw new Error(body.detail || r.statusText);
  return body;
}
function md(text) { return DOMPurify.sanitize(marked.parse(text || "")); }
function esc(s) { return String(s ?? "").replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c])); }
const fmt = (v, n = 1) => (v === null || v === undefined || Number.isNaN(v) ? "–" : Number(v).toFixed(n));
const signed = (v, n = 1) => (v === null || v === undefined ? "–" : (v > 0 ? "+" : v < 0 ? "−" : "") + Math.abs(v).toFixed(n));
const changeClass = (v) => (v <= -1 ? "quieter" : v >= 1 ? "louder" : "");
function runLabel(r) {
  const t = new Date(r.created * 1000).toLocaleTimeString([], { hour: "2-digit", minute: "2-digit" });
  return `${r.has_grid ? "▦" : "•"} ${r.name} (${t})`;
}

// Cropped inferno (dark = quiet, yellow = loud) for levels; a diverging map for differences.
const INFERNO = ["#1b0c41", "#4a0c6b", "#781c6d", "#a52c60", "#cf4446", "#ed6925", "#fb9b06", "#f7d13d", "#fcffa4"];
function inferno(f) { const i = Math.min(INFERNO.length - 1, Math.max(0, Math.round(f * (INFERNO.length - 1)))); return INFERNO[i]; }
const DIFF_COLORS = ["#2166ac", "#67a9cf", "#d1e5f0", "#f7f7f7", "#fddbc7", "#ef8a62", "#b2182b"];

// ---------- chat ----------
function addMsg(cls, html, parent = $("#messages")) {
  const div = document.createElement("div");
  div.className = "msg " + cls;
  div.innerHTML = html;
  parent.appendChild(div);
  $("#messages").scrollTop = $("#messages").scrollHeight;
  linkRuns(div);
  return div;
}
function linkRuns(el) {
  el.querySelectorAll("code").forEach((c) => {
    if (state.byId[c.textContent]) { c.classList.add("run-link"); c.title = "Show on the map"; c.onclick = () => setView({ mode: "single", a: c.textContent }, true); }
  });
}
let toolGroup = null;  // tool calls between two assistant messages fold into one line
function toolBox() {
  if (!toolGroup) {
    toolGroup = document.createElement("details");
    toolGroup.className = "tools";
    toolGroup.innerHTML = "<summary>NICEOPS steps (0)</summary>";
    $("#messages").appendChild(toolGroup);
  }
  return toolGroup;
}
function countTool() { const n = toolGroup.querySelectorAll(".msg.tool:not(.result)").length; toolGroup.querySelector("summary").textContent = `NICEOPS steps (${n})`; }
function setStatus(t) { $("#status").textContent = t; }

function handle(ev) {
  switch (ev.type) {
    case "user": toolGroup = null; addMsg("user", esc(ev.text).replace(/\n/g, "<br>")); break;
    case "status": setStatus("Working… (runs can take a minute or more)"); break;
    case "reasoning": {
      const d = document.createElement("details"); d.className = "reasoning";
      d.innerHTML = `<summary>Reasoning summary</summary>${md(ev.text)}`; $("#messages").appendChild(d); break; }
    case "assistant": toolGroup = null; addMsg("assistant", md(ev.text)); break;
    case "tool_call":
      addMsg("tool", `&#9881; <b>${esc(ev.name)}</b> <code>${esc(JSON.stringify(ev.arguments)).slice(0, 220)}</code>`, toolBox());
      countTool(); setStatus(`Working: ${ev.name}…`);
      if (ev.name === "show_on_map" && Array.isArray(ev.arguments.run_ids)) {
        const ids = ev.arguments.run_ids;
        refreshRuns().then(() => setView({ mode: ids.length === 2 ? "compare" : "single", a: ids[0], b: ids[1] || null,
          metric: ev.arguments.metric || "sel" }, false));
      }
      break;
    case "tool_result": {
      const imgs = (ev.images || []).map((d) => `<img src="data:image/png;base64,${d}" alt="figure from ${esc(ev.name)}">`).join("");
      const box = toolBox();
      addMsg("tool result" + (ev.is_error ? " error" : ""), `&#8627; ${esc(ev.summary || "")}`, box);
      if (imgs) addMsg("tool", imgs);  // figures stay visible
      break; }
    case "run":
      refreshRuns().then(() => {
        const r = state.byId[ev.run_id];
        if (r && r.has_grid && state.view.mode === "single") setView({ mode: "single", a: ev.run_id }, false);
        else render();
      });
      break;
    case "progress": {
      const pct = ev.total ? ` ${Math.round(100 * ev.progress / ev.total)}%` : "";
      setStatus(`Working: ${ev.name}${pct}${ev.message ? " (" + ev.message + ")" : ""}`);
      break; }
    case "ui_action": addMsg("note", esc(ev.text) + " (the assistant will be told)"); break;
    case "error": addMsg("error", esc(ev.text)); break;
    case "done": setStatus(""); $("#send").disabled = false; break;
  }
}

// ---------- runs ----------
async function refreshRuns() {
  const { runs } = await api("/api/runs");
  state.runs = runs.slice().reverse();  // newest first
  state.byId = Object.fromEntries(state.runs.map((r) => [r.run_id, r]));
  const opts = state.runs.map((r) => `<option value="${esc(r.run_id)}">${esc(runLabel(r))}</option>`).join("");
  for (const id of ["#run-a", "#run-b"]) { $(id).innerHTML = `<option value="">(choose a run)</option>` + opts; }
  $("#run-a").value = state.view.a || "";
  $("#run-b").value = state.view.b || "";
  const tb = $("#run-table tbody");
  tb.innerHTML = "";
  for (const r of state.runs) {
    const tr = document.createElement("tr");
    tr.className = "clickable";
    const db = Array.isArray(r.database) ? r.database.join(", ") : (r.database || "");
    tr.innerHTML = `<td>${r.has_grid ? "&#9638;" : "&#8226;"}</td><td>${esc(r.name)}<br><code>${esc(r.run_id)}</code></td>
      <td>${esc(r.exit_status === 0 ? "ok" : r.status)}</td><td>${esc(db.split("/").pop().replace(/_fixed_load_factor\.nod|\.nod/, ""))}</td>
      <td><button class="edit">Edit &amp; rerun</button></td>`;
    tr.onclick = (e) => { if (!e.target.closest("button")) { setView({ mode: "single", a: r.run_id }, true); $("#drawer").hidden = true; } };
    tr.querySelector(".edit").onclick = () => openEditor(r.run_id);
    tb.appendChild(tr);
  }
}

function setView(v, byPlanner) {
  Object.assign(state.view, v);
  if (state.view.mode === "compare" && !state.view.b) {
    // pick the newest other run with the same kind of observers
    const other = state.runs.find((r) => r.run_id !== state.view.a && r.has_grid === (state.byId[state.view.a] || {}).has_grid);
    state.view.b = other ? other.run_id : null;
  }
  $("#mode-single").classList.toggle("active", state.view.mode === "single");
  $("#mode-compare").classList.toggle("active", state.view.mode === "compare");
  $("#label-b").hidden = state.view.mode !== "compare";
  $("#label-a").firstChild.textContent = state.view.mode === "compare" ? "Alternative " : "Run ";
  $("#run-a").value = state.view.a || "";
  $("#run-b").value = state.view.b || "";
  if (byPlanner && state.sid) {
    const ids = state.view.mode === "compare" ? [state.view.b, state.view.a] : [state.view.a];
    api(`/api/sessions/${state.sid}/view`, { method: "POST", body: JSON.stringify({ mode: state.view.mode, runs: ids.filter(Boolean), metric: state.view.metric }) }).catch(() => {});
  }
  render();
}
// In compare mode the first select is the alternative and the second the base ("A minus B").
$("#mode-single").onclick = () => setView({ mode: "single" }, true);
$("#mode-compare").onclick = () => setView({ mode: "compare" }, true);
$("#run-a").onchange = (e) => setView({ a: e.target.value || null }, true);
$("#run-b").onchange = (e) => setView({ b: e.target.value || null }, true);
$("#metric").onchange = (e) => setView({ metric: e.target.value }, true);
$("#open-runs").onclick = () => { $("#drawer").hidden = false; };
$("#close-runs").onclick = () => { $("#drawer").hidden = true; };

// ---------- map ----------
const map = L.map("map", { zoomControl: true }).setView([40.96, -72.25], 12);
L.tileLayer("https://{s}.tile.openstreetmap.org/{z}/{x}/{y}.png", { maxZoom: 18, attribution: "&copy; OpenStreetMap contributors" }).addTo(map);
const legend = L.control({ position: "bottomright" });
legend.onAdd = () => { const d = L.DomUtil.create("div", "legend"); d.id = "legend"; return d; };
legend.addTo(map);
function clearMap() { state.mapLayers.forEach((l) => map.removeLayer(l)); state.mapLayers = []; $("#legend").innerHTML = ""; $("#legend").style.display = "none"; }
function addLayer(l) { l.addTo(map); state.mapLayers.push(l); return l; }
function mapMessage(text) { const e = $("#map-empty"); e.hidden = !text; e.innerHTML = text ? `<span>${text}</span>` : ""; }

async function loadScenario(name) {
  state.scenario = name || null;
  state.scenarioPlaces = name ? await api(`/api/scenarios/${encodeURIComponent(name)}/places`) : null;
  render();
}
// Place markers, labeled with the run's level (or change) where the run has one.
function drawPlaces(values, kind) {
  const feats = (state.scenarioPlaces && state.scenarioPlaces.features) || [];
  const pts = new Map(feats.map((f) => [f.properties.name, { lat: f.geometry.coordinates[1], lon: f.geometry.coordinates[0], kind: f.properties.kind }]));
  for (const [name, v] of Object.entries(values || {})) if (!pts.has(name) && v.lat !== undefined) pts.set(name, { lat: v.lat, lon: v.lon });
  const group = L.layerGroup();
  for (const [name, p] of pts) {
    const v = values && values[name];
    let label = esc(name);
    if (v && v.value !== undefined && v.value !== null)
      label += kind === "change" ? ` <span class="lv ${changeClass(v.value)}">${signed(v.value)} dB</span>` : ` <span class="lv">${fmt(v.value)} dB</span>`;
    L.circleMarker([p.lat, p.lon], { radius: p.kind === "airport" ? 7 : 5, color: "#111", weight: 1,
      fillColor: p.kind === "airport" ? "#2f5fb3" : "#fff", fillOpacity: 1 })
      .bindTooltip(label, { permanent: true, direction: "right", className: "place-label", offset: [6, 0] }).addTo(group);
  }
  return addLayer(group);
}

async function drawTrack(id, color, dashed) {
  try {
    const tr = await api(`/api/runs/${id}/track`);
    addLayer(L.geoJSON(tr, { style: { color, weight: 3, dashArray: dashed ? "6 5" : null } })).bindTooltip(state.byId[id] ? state.byId[id].name : id);
  } catch (e) { /* a run without a geographic track */ }
}

// ---------- render ----------
async function render() {
  const seq = ++state.renderSeq;
  const v = state.view;
  clearMap();
  mapMessage("");
  if (!v.a || (v.mode === "compare" && !v.b)) {
    drawPlaces(null);
    mapMessage(state.runs.length ? (v.mode === "compare" ? "Choose two runs to compare." : "Choose a run to show its noise footprint.")
                                 : "Ask the assistant for an analysis; its noise footprints appear here.");
    $("#results-title").textContent = "Results";
    $("#results-body").innerHTML = `<p class="hint">Results appear here when a run is shown.</p>`;
    drawProfile([]);
    if (state.scenarioPlaces && state.scenarioPlaces.features.length) map.fitBounds(L.geoJSON(state.scenarioPlaces).getBounds().pad(0.15));
    return;
  }
  if (v.mode === "single") await renderSingle(v.a, seq); else await renderCompare(v.b, v.a, seq);
}

async function renderSingle(id, seq) {
  const r = state.byId[id] || {};
  const ov = await api(`/api/runs/${id}/overview`).catch((e) => ({ error: e.message }));
  if (seq !== state.renderSeq) return;
  const metrics = Object.entries(ov.levels || {}).filter(([, x]) => x && x.grid).map(([m]) => m);
  setMetricOptions(metrics.length ? metrics : ["sel"]);
  const metric = state.view.metric;
  let bounds = null;
  if (r.has_grid) {
    try {
      const gj = await api(`/api/runs/${id}/footprint?metric=${metric}`);
      if (seq !== state.renderSeq) return;
      const edges = gj.meta.edges || [];
      const lo = edges[0], hi = edges[edges.length - 1], span = Math.max(1, hi - lo);
      const layer = addLayer(L.geoJSON(gj, { style: (f) => ({ weight: 0.4, color: "#000", opacity: 0.25,
        fillColor: inferno((f.properties.low - lo) / span), fillOpacity: 0.4 + 0.35 * (f.properties.low - lo) / span }),
        onEachFeature: (f, l) => l.bindTooltip(`${metric.toUpperCase()} ${f.properties.low}–${f.properties.high} dB`) }));
      $("#legend").style.display = "";
      $("#legend").innerHTML = `<b>${metric.toUpperCase()}, dB</b><br>` + edges.slice(0, -1).reverse().map((e) =>
        `<i style="background:${inferno((e - lo) / span)}"></i>${e}–${e + (edges[1] - edges[0])}`).join("<br>");
      if (layer.getLayers().length) bounds = layer.getBounds();
    } catch (e) { mapMessage(`No footprint: ${esc(e.message)}`); }
  } else {
    mapMessage("This run was evaluated at named places only, so it has no footprint to draw. Its levels are on the place labels and in the table below.");
  }
  const values = {};
  for (const p of ov.places || []) values[p.name] = { value: p[`${metric}_db`] ?? p.sel_db, lat: p.lat, lon: p.lon };
  const pl = drawPlaces(values, "level");
  await drawTrack(id, "#00b7c7", false);
  if (seq !== state.renderSeq) return;
  map.invalidateSize();
  if (bounds) map.fitBounds(bounds.pad(0.03), { animate: false });
  else if (pl.getLayers().length) map.fitBounds(L.featureGroup(pl.getLayers()).getBounds().pad(0.2));
  $("#results-title").textContent = `Results: ${r.name || id}`;
  $("#results-body").innerHTML = singleHtml(ov, metric);
  drawProfile([id]);
}

function singleHtml(ov, metric) {
  if (ov.error) return `<p class="msg error">${esc(ov.error)}</p>`;
  const lv = (ov.levels || {})[metric] || {};
  let h = "";
  if (lv.areas_km2) {
    h += `<div class="kpis">` + [55, 60, 65, 70].filter((L) => lv.areas_km2[L] !== undefined).map((L) =>
      `<div class="kpi"><b>${fmt(lv.areas_km2[L], 1)} km²</b><span>${metric.toUpperCase()} ≥ ${L} dB</span></div>`).join("") + `</div>`;
  }
  const pl = ov.places || [];
  if (pl.length) {
    const cols = Object.keys(pl[0]).filter((k) => k.endsWith("_db"));
    h += `<table><tr><th>Place</th>${cols.map((c) => `<th>${c.replace("_db", "").toUpperCase()}, dB</th>`).join("")}</tr>` +
      pl.map((p) => `<tr><td>${esc(p.name)}</td>${cols.map((c) => `<td>${fmt(p[c])}</td>`).join("")}</tr>`).join("") + `</table>`;
  } else {
    h += `<p class="hint">No named places in this run. Ask the assistant to include the site's places.</p>`;
  }
  const watch = [];
  if (lv.edge_db !== undefined && lv.edge_db !== null && lv.edge_db >= 55)
    watch.push(`The ${metric.toUpperCase()} reaches ${fmt(lv.edge_db)} dB at the grid's edge: areas at lower levels are cut off.`);
  if (Array.isArray(ov.source_envelope)) ov.source_envelope.slice(0, 3).forEach((w) => watch.push(w));
  (ov.server_notes || []).forEach((n) => watch.push(n));
  if (watch.length) h += watch.map((w) => `<div class="watch">${esc(w)}</div>`).join("");
  const f = ov.flight;
  if (f) h += `<details class="more" open><summary>Flight conditions (still air)</summary>
    max sink ${fmt(f.max_sink_rate_fpm, 0)} ft/min${f.max_sink_rate_below_40kt_fpm !== undefined ? ` (${fmt(f.max_sink_rate_below_40kt_fpm, 0)} below 40 kt)` : ""};
    max deceleration ${fmt(f.max_deceleration_kt_per_s, 2)} kt/s; max bank ${fmt(f.max_bank_deg, 0)}°</details>`;
  h += `<details class="more"><summary>Model and settings</summary>${esc((ov.physics || []).join(" "))}<br>${esc(JSON.stringify(ov.options || {}))}</details>`;
  return h;
}

async function renderCompare(base, alt, seq) {
  const ra = state.byId[base] || {}, rb = state.byId[alt] || {};
  let cmp = null, err = null;
  try { cmp = await api(`/api/compare?base=${encodeURIComponent(base)}&alt=${encodeURIComponent(alt)}`); } catch (e) { err = e.message; }
  if (seq !== state.renderSeq) return;
  const metrics = cmp ? Object.entries(cmp.metrics || {}).filter(([, x]) => typeof x === "object").map(([m]) => m) : ["sel"];
  setMetricOptions(metrics.length ? metrics : ["sel"]);
  const metric = state.view.metric;
  let bounds = null;
  if (ra.has_grid && rb.has_grid && !err) {
    try {
      const gj = await api(`/api/difference?base=${base}&alt=${alt}&metric=${metric}`);
      if (seq !== state.renderSeq) return;
      const edges = gj.meta.edges;
      const dl = addLayer(L.geoJSON(gj, { style: (f) => ({ weight: 0.3, color: "#000", opacity: 0.2,
        fillColor: DIFF_COLORS[edges.indexOf(f.properties.low)] || "#999", fillOpacity: f.properties.low === -1 ? 0.06 : 0.6 }),
        onEachFeature: (f, l) => l.bindTooltip(`change ${f.properties.low} to ${f.properties.high} dB`) }));
      if (dl.getLayers().length) bounds = dl.getBounds();
      const label = (i) => (i === 0 ? `below ${edges[1]}` : i === edges.length - 2 ? `above ${edges[i]}` : `${edges[i]} to ${edges[i + 1]}`);
      $("#legend").style.display = "";
      $("#legend").innerHTML = `<b>${metric.toUpperCase()} change, dB</b><br>blue quieter, red louder<br>` +
        DIFF_COLORS.map((c, i) => `<i style="background:${c}"></i>${label(i)}`).reverse().join("<br>");
    } catch (e) { mapMessage(`No difference map: ${esc(e.message)}`); }
  } else if (!err) {
    mapMessage("At least one of these runs has no footprint; the place changes are on the labels and in the table.");
  }
  const values = {};
  for (const p of ((cmp || {}).places || {}).levels || []) {
    const c = p[metric] || p.sel;
    if (c) values[p.name] = { value: c.change };
  }
  drawPlaces(values, "change");
  await drawTrack(base, "#00b7c7", true);
  await drawTrack(alt, "#e6007e", false);
  if (seq !== state.renderSeq) return;
  map.invalidateSize();
  if (bounds) map.fitBounds(bounds.pad(0.03), { animate: false });
  $("#results-title").textContent = `Change: ${rb.name || alt} vs ${ra.name || base}`;
  $("#results-body").innerHTML = err ? `<p class="msg error">${esc(err)}</p>` : compareHtml(cmp, metric, ra, rb);
  drawProfile([base, alt]);
}

function compareHtml(c, metric, ra, rb) {
  const m = (c.metrics || {})[metric];
  let h = `<p class="hint">${esc(rb.name)} (solid magenta) minus ${esc(ra.name)} (dashed cyan). Negative is quieter.</p>`;
  if (c.warning) h += `<div class="watch">${esc(c.warning)}</div>`;
  if (m && typeof m === "object" && m.energy_mean_db) {
    h += `<div class="kpis"><div class="kpi"><b class="${changeClass(m.energy_mean_db.change)}">${signed(m.energy_mean_db.change)} dB</b><span>energy-mean change</span></div>
      <div class="kpi"><b>${Math.round(100 * m.share_of_region_quieter_by_1db_or_more)}%</b><span>quieter by ≥ 1 dB</span></div>
      <div class="kpi"><b>${Math.round(100 * m.share_of_region_louder_by_1db_or_more)}%</b><span>louder by ≥ 1 dB</span></div></div>`;
  }
  const pl = (c.places || {}).levels || [];
  if (pl.length) {
    h += `<table><tr><th>Place</th><th>${esc(ra.name)}</th><th>${esc(rb.name)}</th><th>Change, dB</th></tr>` + pl.map((p) => {
      const x = p[metric] || p.sel || {};
      return `<tr><td>${esc(p.name)}</td><td>${fmt(x.base)}</td><td>${fmt(x.alternative)}</td><td class="${changeClass(x.change)}">${signed(x.change)}</td></tr>`;
    }).join("") + `</table>`;
  }
  if (m && m.area_at_or_above_km2) {
    h += `<table><tr><th>${metric.toUpperCase()} at or above</th><th>${esc(ra.name)}, km²</th><th>${esc(rb.name)}, km²</th></tr>` +
      Object.entries(m.area_at_or_above_km2).filter(([L]) => +L <= 75).map(([L, a]) => `<tr><td>${L} dB</td><td>${fmt(a.base, 2)}</td><td>${fmt(a.alternative, 2)}</td></tr>`).join("") + `</table>`;
  }
  if (typeof m === "string") h += `<p class="hint">${esc(m)}</p>`;
  return h;
}

function setMetricOptions(ms) {
  const cur = state.view.metric;
  $("#metric").innerHTML = ms.map((m) => `<option value="${m}">${m.toUpperCase()}</option>`).join("");
  if (!ms.includes(cur)) state.view.metric = ms[0];
  $("#metric").value = state.view.metric;
}

// ---------- flight profile ----------
async function drawProfile(ids) {
  const panels = [["height_ft", "height<br>ft AGL"], ["speed_kt", "speed<br>kt"], ["flight_path_angle_deg", "path<br>angle °"], ["sink_rate_fpm", "sink<br>ft/min"]];
  const colors = ids.length === 2 ? ["#00b7c7", "#e6007e"] : ["#00b7c7"];
  const traces = [];
  for (const [k, id] of ids.entries()) {
    const p = await api(`/api/runs/${id}/profile`).catch(() => null);
    if (!p) continue;
    for (const s of p.series) panels.forEach(([key], j) => traces.push({
      x: s.to_end_nm, y: s[key], name: (state.byId[id] || {}).name || id, legendgroup: id, showlegend: j === 0,
      xaxis: "x", yaxis: j ? `y${j + 1}` : "y", mode: "lines",
      line: { width: 1.8, color: colors[k % colors.length], dash: ids.length === 2 && k === 0 ? "dash" : "solid" } }));
  }
  const dark = window.matchMedia("(prefers-color-scheme: dark)").matches;
  const grid = dark ? "#313744" : "#e3e6ec";
  const n = panels.length, gap = 0.04, hgt = (1 - gap * (n - 1)) / n;
  const layout = { margin: { l: 70, r: 8, t: 4, b: 34 }, paper_bgcolor: "rgba(0,0,0,0)", plot_bgcolor: "rgba(0,0,0,0)",
    font: { color: dark ? "#e6e9ef" : "#1d2330", size: 10 }, showlegend: ids.length === 2, legend: { orientation: "h", y: 1.08, x: 0 },
    xaxis: { title: { text: "distance to the end of the track, nmi" }, autorange: "reversed", gridcolor: grid, anchor: `y${n}` } };
  panels.forEach(([, label], j) => {
    const top = 1 - j * (hgt + gap);
    layout[j ? `yaxis${j + 1}` : "yaxis"] = { domain: [top - hgt, top], title: { text: label, font: { size: 9 }, standoff: 4 }, gridcolor: grid, zeroline: false };
  });
  traces.forEach((t) => { t.xaxis = "x"; });
  $("#profile-hint").textContent = ids.length ? "" : "(shown with a run)";
  if (typeof Plotly === "undefined") { $("#profile").innerHTML = `<p class="msg error">The chart library did not load (no network to cdn.jsdelivr.net?).</p>`; return; }
  Plotly.react("profile", traces, layout, { responsive: true, displaylogo: false, modeBarButtonsToRemove: ["lasso2d", "select2d"] });
}

// ---------- editor ----------
async function openEditor(id) {
  try {
    const p = await api(`/api/runs/${id}/procedure`);
    $("#editor").hidden = false;
    $("#editor-run").textContent = id;
    $("#editor").dataset.run = id;
    $("#editor-json").value = JSON.stringify(p.procedure, null, 2);
    $("#editor-status").textContent = "";
  } catch (e) { $("#editor").hidden = false; $("#editor-json").value = ""; $("#editor-status").textContent = `Cannot edit ${id}: ${e.message}`; }
}
$("#editor-close").onclick = () => { $("#editor").hidden = true; };
$("#rerun-btn").onclick = async () => {
  let proc;
  try { proc = JSON.parse($("#editor-json").value); } catch (e) { $("#editor-status").textContent = "Not valid JSON: " + e.message; return; }
  $("#editor-status").textContent = "Flying and running…";
  try {
    const base = $("#editor").dataset.run;
    const r = await api(`/api/sessions/${state.sid}/actions/rerun`, { method: "POST", body: JSON.stringify({ run_id: base, procedure: proc }) });
    $("#editor-status").textContent = `Done: ${r.run_id} (${r.status}, ${r.wall_time_s} s)`;
    await refreshRuns();
    $("#drawer").hidden = true;
    setView({ mode: "compare", a: r.run_id, b: base }, true);
  } catch (e) { $("#editor-status").textContent = e.message; }
};

// ---------- session ----------
async function newSession() {
  if (state.source) state.source.close();
  $("#messages").innerHTML = "";
  toolGroup = null;
  try {
    const s = await api("/api/sessions", { method: "POST", body: JSON.stringify({}) });
    state.sid = s.session_id;
    $("#session-info").textContent = `${s.provider}${s.model ? " · " + s.model : ""} · knowledge: ${s.knowledge}`;
    $("#session-info").title = `session ${s.session_id}`;
    state.source = new EventSource(`/api/sessions/${s.session_id}/events`);
    state.source.onmessage = (m) => handle(JSON.parse(m.data));
  } catch (e) { $("#session-info").textContent = "No session: " + e.message; addMsg("error", esc(e.message)); }
}
$("#composer").onsubmit = async (e) => {
  e.preventDefault();
  const text = $("#input").value.trim();
  if (!text || !state.sid) return;
  $("#input").value = "";
  $("#send").disabled = true;
  try { await api(`/api/sessions/${state.sid}/messages`, { method: "POST", body: JSON.stringify({ text }) }); }
  catch (err) { addMsg("error", esc(err.message)); $("#send").disabled = false; }
};
$("#input").addEventListener("keydown", (e) => { if (e.key === "Enter" && !e.shiftKey) { e.preventDefault(); $("#composer").requestSubmit(); } });
$("#new-session").onclick = newSession;

// ---------- start ----------
(async () => {
  const { scenarios } = await api("/api/scenarios");
  $("#scenario").innerHTML = `<option value="">(none)</option>` + scenarios.map((s) => `<option>${esc(s)}</option>`).join("");
  $("#scenario").onchange = (e) => loadScenario(e.target.value);
  await refreshRuns();
  // ?view=1 shows results without a conversation; ?runs=a[,b] shows a run, or b minus a; ?scenario=name
  const q = new URLSearchParams(location.search);
  const scen = q.get("scenario") || (scenarios.includes("east-hampton") ? "east-hampton" : "");
  $("#scenario").value = scen;
  state.scenario = scen || null;
  state.scenarioPlaces = scen ? await api(`/api/scenarios/${encodeURIComponent(scen)}/places`) : null;
  const ids = (q.get("runs") || "").split(",").filter(Boolean);
  if (ids.length === 2) setView({ mode: "compare", a: ids[1], b: ids[0] }, false);
  else if (ids.length === 1) setView({ mode: "single", a: ids[0] }, false);
  else {
    const latest = state.runs.find((r) => r.has_grid);
    setView({ mode: "single", a: latest ? latest.run_id : null }, false);
  }
  if (q.get("view")) { $("#session-info").textContent = "view only (no conversation)"; $("#chat").style.display = "none"; $("main").style.gridTemplateColumns = "1fr"; return; }
  await newSession();
})();
