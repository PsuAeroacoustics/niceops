// NICEOPS assistant UI: chat with the agent on the left; map, flight profiles and runs on the right.
"use strict";

const $ = (s) => document.querySelector(s);
const state = { sid: null, source: null, checked: [], runs: [], mapLayers: [], placesLayer: null, scenario: null };

// ---------- helpers ----------
async function api(path, opts = {}) {
  const r = await fetch(path, { headers: { "Content-Type": "application/json" }, ...opts });
  const body = await r.json().catch(() => ({}));
  if (!r.ok) throw new Error(body.detail || r.statusText);
  return body;
}
function md(text) { return DOMPurify.sanitize(marked.parse(text || "")); }
function esc(s) { return String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c])); }
function addMsg(cls, html) {
  const div = document.createElement("div");
  div.className = "msg " + cls;
  div.innerHTML = html;
  $("#messages").appendChild(div);
  $("#messages").scrollTop = $("#messages").scrollHeight;
  linkRuns(div);
  return div;
}
function linkRuns(el) {
  // Make run ids the agent mentions clickable: they show that run on the map.
  const ids = new Set(state.runs.map((r) => r.run_id));
  el.querySelectorAll("code").forEach((c) => {
    if (ids.has(c.textContent)) { c.classList.add("run-link"); c.onclick = () => showRuns([c.textContent]); }
  });
}

// Cropped inferno (dark = quiet, yellow = loud) for levels; a diverging map for differences.
const INFERNO = ["#1b0c41", "#4a0c6b", "#781c6d", "#a52c60", "#cf4446", "#ed6925", "#fb9b06", "#f7d13d", "#fcffa4"];
function inferno(f) { const i = Math.min(INFERNO.length - 1, Math.max(0, Math.round(f * (INFERNO.length - 1)))); return INFERNO[i]; }
const DIFF_COLORS = ["#2166ac", "#67a9cf", "#d1e5f0", "#f7f7f7", "#fddbc7", "#ef8a62", "#b2182b"];

// ---------- map ----------
const map = L.map("map", { zoomControl: true }).setView([40.96, -72.25], 12);
L.tileLayer("https://{s}.tile.openstreetmap.org/{z}/{x}/{y}.png", {
  maxZoom: 18, attribution: "&copy; OpenStreetMap contributors" }).addTo(map);
let legend = L.control({ position: "bottomright" });
legend.onAdd = () => { const d = L.DomUtil.create("div", "legend"); d.id = "legend"; return d; };
legend.addTo(map);

function clearMap() { state.mapLayers.forEach((l) => map.removeLayer(l)); state.mapLayers = []; $("#legend").innerHTML = ""; }
function addLayer(l) { l.addTo(map); state.mapLayers.push(l); return l; }

async function loadPlaces(scenario) {
  if (state.placesLayer) map.removeLayer(state.placesLayer);
  if (!scenario) return;
  const gj = await api(`/api/scenarios/${encodeURIComponent(scenario)}/places`);
  state.placesLayer = L.geoJSON(gj, {
    pointToLayer: (f, ll) => L.circleMarker(ll, { radius: f.properties.kind === "airport" ? 7 : 5, color: "#111", weight: 1,
      fillColor: f.properties.kind === "airport" ? "#2f5fb3" : "#fff", fillOpacity: 1 })
      .bindTooltip(f.properties.name, { permanent: true, direction: "right", className: "place-label", offset: [6, 0] }),
  }).addTo(map);
  if (gj.features.length) map.fitBounds(state.placesLayer.getBounds().pad(0.15));
}

async function showRuns(ids) {
  clearMap();
  const caption = [];
  try {
    if (ids.length === 1) {
      const gj = await api(`/api/runs/${ids[0]}/footprint`);
      const edges = gj.meta.edges || [];
      const lo = edges[0], hi = edges[edges.length - 1];
      const layer = addLayer(L.geoJSON(gj, { style: (f) => ({ weight: 0.4, color: "#000", opacity: 0.25,
        fillColor: inferno((f.properties.low - lo) / Math.max(1, hi - lo)),
        fillOpacity: 0.2 + 0.45 * (f.properties.low - lo) / Math.max(1, hi - lo) }),
        onEachFeature: (f, l) => l.bindTooltip(`${f.properties.metric.toUpperCase()} ${f.properties.low}-${f.properties.high} dB`) }));
      $("#legend").innerHTML = `<b>${gj.meta.metric.toUpperCase()}, dB</b><br>` + edges.slice(0, -1).reverse().map((e, i, a) =>
        `<i style="background:${inferno((e - lo) / Math.max(1, hi - lo))}"></i>${e}-${e + (edges[1] - edges[0])}`).join("<br>");
      if (layer.getLayers().length) map.fitBounds(layer.getBounds().pad(0.05));
      caption.push(`Footprint of ${ids[0]}`);
    } else if (ids.length === 2) {
      const gj = await api(`/api/difference?base=${ids[0]}&alt=${ids[1]}`);
      const edges = gj.meta.edges;
      const dl = addLayer(L.geoJSON(gj, { style: (f) => ({ weight: 0.3, color: "#000", opacity: 0.2,
        fillColor: DIFF_COLORS[edges.indexOf(f.properties.low)] || "#999",
        fillOpacity: f.properties.low === -1 ? 0.08 : 0.6 }),  // the no-change band stays nearly clear
        onEachFeature: (f, l) => l.bindTooltip(`change ${f.properties.low} to ${f.properties.high} dB`) }));
      if (dl.getLayers().length) map.fitBounds(dl.getBounds().pad(0.05));
      const label = (i) => (i === 0 ? `below ${edges[1]}` : i === edges.length - 2 ? `above ${edges[i]}` : `${edges[i]} to ${edges[i + 1]}`);
      $("#legend").innerHTML = "<b>SEL change, dB</b><br>(second minus first)<br>" +
        DIFF_COLORS.map((c, i) => `<i style="background:${c}"></i>${label(i)}`).reverse().join("<br>");
      caption.push(`Difference: ${ids[1]} minus ${ids[0]}, where either is at least ${gj.meta.floor_db} dB. Blue is quieter.`);
    }
    const colors = ["#00b7c7", "#e6007e"];
    for (const [k, id] of ids.entries()) {
      const tr = await api(`/api/runs/${id}/track`);
      addLayer(L.geoJSON(tr, { style: { color: colors[k % 2], weight: 2.5, dashArray: k === 0 && ids.length > 1 ? "6 4" : null } }))
        .bindTooltip(id);
    }
  } catch (e) { caption.push(`Cannot map: ${e.message}`); }
  $("#map-caption").textContent = caption.join(" ");
  activateTab("map");
  showProfiles(ids);
}

// ---------- profiles ----------
async function showProfiles(ids) {
  const panels = [["height_ft", "height above ground, ft"], ["speed_kt", "speed, kt"],
                  ["flight_path_angle_deg", "flight path angle, deg"], ["load_factor", "load factor, g"]];
  const traces = [];
  for (const id of ids) {
    const p = await api(`/api/runs/${id}/profile`).catch(() => null);
    if (!p) continue;
    for (const s of p.series) panels.forEach(([key], k) => traces.push({
      x: s.t, y: s[key], name: id, legendgroup: id, showlegend: k === 0, xaxis: "x", yaxis: k ? `y${k + 1}` : "y",
      mode: "lines", line: { width: 1.6 } }));
  }
  const dark = window.matchMedia("(prefers-color-scheme: dark)").matches;
  const layout = { grid: { rows: 4, columns: 1, shared_xaxes: true }, margin: { l: 60, r: 10, t: 10, b: 40 },
    paper_bgcolor: "rgba(0,0,0,0)", plot_bgcolor: "rgba(0,0,0,0)", font: { color: dark ? "#e6e9ef" : "#1d2330", size: 11 },
    legend: { orientation: "h", y: 1.04 }, xaxis: { title: "time, s" } };
  panels.forEach(([, label], k) => { layout[k ? `yaxis${k + 1}` : "yaxis"] = { title: { text: label, font: { size: 10 } } }; });
  Plotly.react("profile", traces, layout, { responsive: true, displaylogo: false });
}

// ---------- runs ----------
async function refreshRuns() {
  const { runs } = await api("/api/runs");
  state.runs = runs.reverse();
  const tb = $("#run-table tbody");
  tb.innerHTML = "";
  for (const r of state.runs) {
    const tr = document.createElement("tr");
    const db = Array.isArray(r.database) ? r.database.join(", ") : (r.database || "");
    tr.innerHTML = `<td><input type="checkbox" ${state.checked.includes(r.run_id) ? "checked" : ""}></td>
      <td><code>${esc(r.run_id)}</code></td><td>${esc(r.status)}</td><td>${esc(db.split("/").pop())}</td>
      <td><button class="edit">Edit &amp; rerun</button></td>`;
    tr.querySelector("input").onchange = (e) => toggleRun(r.run_id, e.target.checked);
    tr.querySelector(".edit").onclick = () => openEditor(r.run_id);
    tb.appendChild(tr);
  }
}
function toggleRun(id, on) {
  state.checked = state.checked.filter((x) => x !== id);
  if (on) state.checked.push(id);
  if (state.checked.length > 2) state.checked = state.checked.slice(-2);
  refreshRuns();
  $("#compare-btn").disabled = state.checked.length !== 2;
  if (state.checked.length) showRuns(state.checked); else clearMap();
}
$("#compare-btn").onclick = async () => {
  const [base, alternative] = state.checked;
  $("#compare-out").textContent = "Comparing...";
  try {
    const c = await api(`/api/sessions/${state.sid}/actions/compare`, { method: "POST", body: JSON.stringify({ base, alternative }) });
    const m = (c.metrics || {}).sel || {};
    const areas = m.area_at_or_above_km2 || {};
    $("#compare-out").innerHTML = `<p><b>${esc(alternative)}</b> minus <b>${esc(base)}</b>: energy-mean SEL change
      <b>${m.energy_mean_db ? m.energy_mean_db.change : "?"} dB</b>; ${Math.round(100 * (m.share_of_region_quieter_by_1db_or_more || 0))}%
      of the region quieter by 1 dB or more, ${Math.round(100 * (m.share_of_region_louder_by_1db_or_more || 0))}% louder.</p>
      <table><tr><th>SEL at or above</th><th>${esc(base)}, km&sup2;</th><th>${esc(alternative)}, km&sup2;</th></tr>
      ${Object.entries(areas).map(([lv, a]) => `<tr><td>${lv} dB</td><td>${a.base}</td><td>${a.alternative}</td></tr>`).join("")}</table>
      <p class="hint">The assistant will be told about this comparison with your next message.</p>`;
  } catch (e) { $("#compare-out").textContent = e.message; }
};

async function openEditor(id) {
  try {
    const p = await api(`/api/runs/${id}/procedure`);
    $("#editor").hidden = false;
    $("#editor-run").textContent = id;
    $("#editor").dataset.run = id;
    $("#editor-json").value = JSON.stringify(p.procedure, null, 2);
    $("#editor-status").textContent = "";
  } catch (e) { alertNote(`Cannot edit ${id}: ${e.message}`); }
}
$("#editor-close").onclick = () => { $("#editor").hidden = true; };
$("#rerun-btn").onclick = async () => {
  let proc;
  try { proc = JSON.parse($("#editor-json").value); } catch (e) { $("#editor-status").textContent = "Not valid JSON: " + e.message; return; }
  $("#editor-status").textContent = "Flying and running...";
  try {
    const r = await api(`/api/sessions/${state.sid}/actions/rerun`, { method: "POST",
      body: JSON.stringify({ run_id: $("#editor").dataset.run, procedure: proc }) });
    $("#editor-status").textContent = `Done: ${r.run_id} (${r.status}, ${r.wall_time_s} s)`;
    await refreshRuns();
    state.checked = [$("#editor").dataset.run, r.run_id];
    $("#compare-btn").disabled = false;
    refreshRuns();
    showRuns(state.checked);
  } catch (e) { $("#editor-status").textContent = e.message; }
};
function alertNote(text) { addMsg("note", esc(text)); }

// ---------- tabs ----------
function activateTab(name) {
  document.querySelectorAll("#tabs button").forEach((b) => b.classList.toggle("active", b.dataset.tab === name));
  document.querySelectorAll(".tab").forEach((t) => t.classList.toggle("active", t.id === "tab-" + name));
  if (name === "map") setTimeout(() => map.invalidateSize(), 50);
  if (name === "profile") setTimeout(() => Plotly.Plots.resize("profile"), 50);
}
document.querySelectorAll("#tabs button").forEach((b) => (b.onclick = () => activateTab(b.dataset.tab)));

// ---------- conversation ----------
let statusEl = null;
function setStatus(text) {
  if (!statusEl) { statusEl = document.createElement("div"); statusEl.id = "status"; $("#chat").insertBefore(statusEl, $("#composer")); }
  statusEl.textContent = text;
}
function handle(ev) {
  switch (ev.type) {
    case "user": addMsg("user", esc(ev.text).replace(/\n/g, "<br>")); break;
    case "status": setStatus("Working..."); break;
    case "reasoning": {
      const d = document.createElement("details"); d.className = "reasoning";
      d.innerHTML = `<summary>Reasoning summary</summary>${md(ev.text)}`; $("#messages").appendChild(d); break; }
    case "assistant": addMsg("assistant", md(ev.text)); break;
    case "tool_call": addMsg("tool", `&#9881; <b>${esc(ev.name)}</b> <code>${esc(JSON.stringify(ev.arguments)).slice(0, 220)}</code>`); break;
    case "tool_result": {
      const imgs = (ev.images || []).map((d) => `<img src="data:image/png;base64,${d}" alt="figure from ${esc(ev.name)}">`).join("");
      addMsg("tool" + (ev.is_error ? " error" : ""), `&#8627; ${esc(ev.summary || "")}${imgs}`); break; }
    case "run": refreshRuns().then(() => { state.checked = [ev.run_id]; refreshRuns(); showRuns([ev.run_id]); }); break;
    case "ui_action": addMsg("note", esc(ev.text) + " (the assistant will be told)"); break;
    case "error": addMsg("error", esc(ev.text)); break;
    case "done": setStatus(""); $("#send").disabled = false; break;
  }
}
async function newSession() {
  if (state.source) state.source.close();
  $("#messages").innerHTML = "";
  try {
    const s = await api("/api/sessions", { method: "POST", body: JSON.stringify({}) });
    state.sid = s.session_id;
    $("#session-info").textContent = `${s.provider}${s.model ? " / " + s.model : ""}, knowledge: ${s.knowledge}, session ${s.session_id}`;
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
  $("#scenario").onchange = (e) => loadPlaces(e.target.value);
  if (scenarios.includes("east-hampton")) { $("#scenario").value = "east-hampton"; loadPlaces("east-hampton"); }
  await refreshRuns();
  // ?view=1 shows results without a conversation; ?runs=a,b maps those runs (one: footprint, two: difference).
  const q = new URLSearchParams(location.search);
  const ids = (q.get("runs") || "").split(",").filter(Boolean);
  if (ids.length) { state.checked = ids.slice(0, 2); refreshRuns(); $("#compare-btn").disabled = state.checked.length !== 2; await showRuns(state.checked); }
  if (q.get("view")) { $("#session-info").textContent = "view only (no conversation)"; $("#composer").style.display = "none"; return; }
  await newSession();
})();
