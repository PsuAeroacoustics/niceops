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
    case "route": drawRoutesOnce(ev.run_id); followJobs(); break;
    case "job": jobSeen[ev.job_id] ??= "running"; followJobs(); break;
    case "ui_action": addMsg("note", esc(ev.text) + " (the assistant will be told)"); break;
    case "error": addMsg("error", esc(ev.text)); break;
    case "done": setStatus(""); $("#send").disabled = false; break;
  }
}

// ---------- background jobs ----------
// Read from the server's job folders, so a page opened again shows the searches an earlier one started.
const jobSeen = {};  // job id -> its last status here
let jobTimer = null;
const JOB_WHAT = { plan_route: "Route search", run_analysis: "Analysis", sensitivity: "Sensitivity study" };
function ago(s) { return s < 90 ? `${Math.round(s)} s` : s < 5400 ? `${Math.round(s / 60)} min` : `${fmt(s / 3600)} h`; }
function jobRow(j) {
  const what = `<b>${esc(JOB_WHAT[j.function] || j.function)}</b> ${esc(j.name)}`;
  if (j.status !== "running") return `${what}: ${esc(j.outcome || j.error || j.status)}`;
  const pct = Math.round(100 * (j.progress || 0));
  return `${what} <progress max="100" value="${pct}"></progress> ${pct}% · ${esc(j.message || "")} · ${ago(j.elapsed_s)}`;
}
async function followJobs() {
  clearTimeout(jobTimer);
  let list = [];
  try { list = (await api("/api/jobs")).jobs; } catch (e) { jobTimer = setTimeout(followJobs, 10000); return; }
  const running = list.filter((j) => j.status === "running");
  const box = $("#jobs");
  box.hidden = !running.length;
  box.innerHTML = "";
  for (const j of running) {
    const div = document.createElement("div");
    div.className = "job";
    div.innerHTML = `${jobRow(j)} <button>Stop</button>`;
    const stop = div.querySelector("button");
    stop.onclick = async () => {  // twice, since what it found is lost; a browser dialog would hold up the page
      if (stop.textContent === "Stop") { stop.textContent = "Stop and lose its results?"; clearTimeout(jobTimer); jobTimer = setTimeout(followJobs, 6000); return; }
      try { await api(`/api/jobs/${encodeURIComponent(j.job_id)}/cancel`, { method: "POST" }); } catch (e) { addMsg("error", esc(e.message)); }
      followJobs();
    };
    box.appendChild(div);
  }
  for (const j of list) {
    const before = jobSeen[j.job_id];
    jobSeen[j.job_id] = j.status;
    if (before === "running" && j.status !== "running") await jobEnded(j).catch(() => {});  // the next poll must come
  }
  drawSearches(list.filter((j) => j.function === "plan_route" && j.status === "finished" && j.run_id && j.has_routes));
  if (running.length) jobTimer = setTimeout(followJobs, 3000);
}
async function jobEnded(j) {
  if (j.status !== "cancelled") addMsg("note", `${jobRow(j)} (the assistant will be told)`);
  if (state.sid) await api(`/api/sessions/${state.sid}/jobs/${encodeURIComponent(j.job_id)}/ended`, { method: "POST" }).catch(() => {});
  if (j.status !== "finished") return;
  if (j.function === "plan_route") { if (j.run_id && j.has_routes) drawRoutesOnce(j.run_id); return; }
  await refreshRuns();
  // A comparison on the map stays, unless this is the rerun the planner asked for in the editor.
  if (j.function === "run_analysis" && j.run_id && (state.byId[j.run_id] || {}).has_grid
      && (state.view.mode === "single" || state.rerunJob === j.job_id)) setView({ mode: "single", a: j.run_id }, false);
}
function drawSearches(list) {
  const box = $("#searches");
  box.innerHTML = list.length ? "<h3>Route searches</h3>" : "";
  for (const j of list) {
    const div = document.createElement("div");
    div.className = "job";
    div.innerHTML = `${jobRow(j)} <button>Show on the map</button>`;
    div.querySelector("button").onclick = () => { drawRoutes(j.run_id); $("#drawer").hidden = true; };
    box.appendChild(div);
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
const BASE = {
  "Streets (OpenStreetMap)": L.tileLayer("https://{s}.tile.openstreetmap.org/{z}/{x}/{y}.png", { maxZoom: 18, attribution: "&copy; OpenStreetMap contributors" }),
  "Topographic (USGS)": L.tileLayer("https://basemap.nationalmap.gov/arcgis/rest/services/USGSTopo/MapServer/tile/{z}/{y}/{x}", { maxZoom: 16, attribution: "USGS The National Map" }),
};
BASE["Streets (OpenStreetMap)"].addTo(map);
// Site data the planner can switch on. Population and the run's terrain are what NICEOPS reads; the
// relief and land cover are reference layers (NICEOPS uses terrain only when a run is given --terrain,
// and one ground class per run or per microphone, not a land-cover map).
const OVER = {
  population: L.geoJSON(null, { style: (f) => ({ weight: 0.3, color: "#333", opacity: 0.4, fillColor: popColor(f.properties.density_per_km2), fillOpacity: 0.55 }),
    onEachFeature: (f, l) => l.bindTooltip(`${f.properties.population} people, ${f.properties.housing_units ?? "?"} homes<br>${fmt(f.properties.density_per_km2, 0)} per km² (2020 Census block)`) }),
  relief: L.tileLayer("https://basemap.nationalmap.gov/arcgis/rest/services/USGSShadedReliefOnly/MapServer/tile/{z}/{y}/{x}", { maxZoom: 16, opacity: 0.45, attribution: "USGS 3DEP shaded relief" }),
  landcover: L.tileLayer.wms("https://www.mrlc.gov/geoserver/mrlc_display/wms", { layers: "NLCD_2021_Land_Cover_L48", format: "image/png", transparent: true, opacity: 0.5, attribution: "MRLC NLCD 2021" }),
  terrain: L.layerGroup(),
  fixes: L.layerGroup().addTo(map),
  routes: L.layerGroup().addTo(map),
};
const OVER_NAMES = { population: "Population (2020 Census blocks)", relief: "Elevation: shaded relief (USGS 3DEP, reference)",
  landcover: "Land cover (NLCD 2021, reference)", terrain: "Terrain used by the run (--terrain)", fixes: "Procedure fixes",
  routes: "Route search: finalists and baseline" };
const layerControl = L.control.layers(BASE, Object.fromEntries(Object.entries(OVER).map(([k, l]) => [OVER_NAMES[k], l])), { collapsed: true }).addTo(map);
const POP_EDGES = [50, 200, 500, 1000, 2000];
const POP_COLORS = ["#edf8e9", "#bae4b3", "#74c476", "#31a354", "#006d2c", "#00441b"];
function popColor(d) { let i = 0; while (i < POP_EDGES.length && d >= POP_EDGES[i]) i++; return POP_COLORS[i]; }
state.popLoaded = null;
async function loadPopulation() {
  if (!state.scenario || state.popLoaded === state.scenario) return;
  OVER.population.clearLayers();
  try { OVER.population.addData(await api(`/api/scenarios/${encodeURIComponent(state.scenario)}/population`)); state.popLoaded = state.scenario; }
  catch (e) { addMsg("note", `No population layer for this site: ${esc(e.message)}`); }
}
async function loadTerrain(id) {
  OVER.terrain.clearLayers();
  state.terrainInfo = null;
  if (!id) return;
  try {
    const t = await api(`/api/runs/${id}/terrain`);
    L.imageOverlay(`data:image/png;base64,${t.png}`, t.bounds, { opacity: 0.6 }).addTo(OVER.terrain);
    state.terrainInfo = t;
  } catch (e) { /* the run used no --terrain */ }
}
map.on("overlayadd", (e) => { if (e.layer === OVER.population) loadPopulation(); syncLayerBoxes(); });
map.on("overlayremove", () => syncLayerBoxes());
function syncLayerBoxes() { document.querySelectorAll("input[data-layer]").forEach((b) => { b.checked = map.hasLayer(OVER[b.dataset.layer]); }); }
const legend = L.control({ position: "bottomright" });
legend.onAdd = () => { const d = L.DomUtil.create("div", "legend"); d.id = "legend"; return d; };
legend.addTo(map);
function clearMap() { state.mapLayers.forEach((l) => map.removeLayer(l)); state.mapLayers = []; if (typeof OVER !== "undefined") OVER.fixes.clearLayers(); $("#legend").innerHTML = ""; $("#legend").style.display = "none"; }
function addLayer(l) { l.addTo(map); state.mapLayers.push(l); return l; }
function mapMessage(text) { const e = $("#map-empty"); e.hidden = !text; e.innerHTML = text ? `<span>${text}</span>` : ""; }

async function loadScenario(name) {
  state.scenario = name || null;
  state.popLoaded = null;
  if (map.hasLayer(OVER.population)) loadPopulation();
  state.scenarioPlaces = name ? await api(`/api/scenarios/${encodeURIComponent(name)}/places`) : null;
  render();
}
// A run of several tracks gives its SEL per track: at a place under by_track, in the level files as sel:<track>_LAE.
// The levels (or changes) at a place for the metric shown, SEL where it has none: [[track, value]], the track null
// for a level over the whole run. A metric of one track gives that track's; "sel" of several tracks, every track's.
function placeValues(p, metric, key) {
  const [, kind, track] = /^([^:]+)(?::(.*?)(?:_LAE)?)?$/.exec(metric);
  const byTrack = p.by_track || {};
  for (const k of [key(kind), key("sel")]) {
    const all = Object.entries(byTrack).map(([t, levels]) => [t, levels[k]]).filter(([, v]) => v != null);
    const one = all.filter(([t]) => t === track);
    if (one.length) return one;
    if (p[k] != null) return [[null, p[k]]];
    if (all.length) return all;
  }
  return [];
}
const trackOf = (metric) => metric.replace(/^sel:(.*?)(_LAE)?$/, "$1");
const placeName = (p, track) => esc(track === null ? p.name : `${p.name}, ${track}`);
const placeError = (p, cols) => `<tr><td>${esc(p.name)}</td><td colspan="${cols}">${esc(p.error)}</td></tr>`;

// Place markers, labeled with the run's levels (or changes) where the run has them: values[name].levels as
// placeValues gives them, each named by its track where there are several.
function drawPlaces(values, kind) {
  const feats = (state.scenarioPlaces && state.scenarioPlaces.features) || [];
  const pts = new Map(feats.map((f) => [f.properties.name, { lat: f.geometry.coordinates[1], lon: f.geometry.coordinates[0], kind: f.properties.kind }]));
  for (const [name, v] of Object.entries(values || {})) if (!pts.has(name) && v.lat !== undefined) pts.set(name, { lat: v.lat, lon: v.lon });
  const group = L.layerGroup();
  for (const [name, p] of pts) {
    const v = values && values[name];
    let label = esc(name);
    const levels = (v && v.levels) || [];
    for (const [track, x] of levels) {
      if (levels.length > 1) label += `<br>${esc(track)}`;
      label += kind === "change" ? ` <span class="lv ${changeClass(x)}">${signed(x)} dB</span>` : ` <span class="lv">${fmt(x)} dB</span>`;
    }
    L.circleMarker([p.lat, p.lon], { radius: p.kind === "airport" ? 7 : 5, color: "#111", weight: 1,
      fillColor: p.kind === "airport" ? "#2f5fb3" : "#fff", fillOpacity: 1 })
      .bindTooltip(label, { permanent: true, direction: "right", className: "place-label", offset: [6, 0] }).addTo(group);
  }
  return addLayer(group);
}

async function drawFixes(id) {
  OVER.fixes.clearLayers();
  state.fixes = null;
  try {
    const f = await api(`/api/runs/${id}/fixes`);
    state.fixes = f;
    for (const x of f.fixes) {
      const alt = x.alt !== null ? `, ${fmt(x.alt, 0)} ${x.alt_unit}` : "";
      const miss = x.passed_m !== null ? `; passed ${fmt(x.passed_m, 0)} m off` : "";
      L.marker([x.lat, x.lon], { icon: L.divIcon({ className: "", html: "&#9650;", iconSize: [14, 14] }) })
        .bindTooltip(`Fix ${x.segment} (${x.type}${alt})${miss}`, { permanent: true, direction: "top", className: "fix-label", offset: [0, -6] })
        .addTo(OVER.fixes);
    }
  } catch (e) { /* not a procedure */ }
}

// A plan_route search's finalists (route 1 boldest) over the baseline (dashed gray); stays until the next search.
const ROUTE_COLORS = ["#1b9e77", "#7570b3", "#d95f02", "#e7298a", "#66a61e", "#e6ab02"];
let routeSeq = 0, routesDrawn = null;
// By itself a search is drawn once, though both the assistant's result and the job's end say it is there.
function drawRoutesOnce(id) { if (routesDrawn !== id) return drawRoutes(id); }
async function drawRoutes(id) {
  const seq = ++routeSeq;
  routesDrawn = id;
  try {
    const r = await api(`/api/routes/${encodeURIComponent(id)}`);
    if (seq !== routeSeq) return;  // another was asked for meanwhile
    OVER.routes.clearLayers();
    const key = r.metric && r.metric.kind === "max" ? "max_db" : "energy_mean_db";
    if (r.baseline) {
      L.polyline(r.baseline.coordinates.map(([lon, lat]) => [lat, lon]), { color: "#555", weight: 2, dashArray: "6 5" })
        .bindTooltip(`Baseline: ${fmt(r.baseline.score ? r.baseline.score[key] : NaN, 1)} dB, ${fmt(r.baseline.time_s, 0)} s`)
        .addTo(OVER.routes);
    }
    for (const f of r.finalists.slice().reverse()) {
      const ch = f.change_from_baseline ? `${f.change_from_baseline[key] >= 0 ? "+" : ""}${fmt(f.change_from_baseline[key], 1)} dB, ` +
        `${f.change_from_baseline.time_s >= 0 ? "+" : ""}${fmt(f.change_from_baseline.time_s, 0)} s against the baseline` : "";
      const draft = (f.version || "").startsWith("as searched");
      const d = (f.pilot || {}).fastest_descent;
      const sink = d ? `<br>fastest descent ${fmt(d.sink_fpm, 0)} ft/min${d.kias === null ? "" : ` at ${d.kias} KIAS`}` : "";
      const binding = f.binding.length ? `<br>held by: ${esc(f.binding.join("; "))}` : "";
      L.polyline(f.coordinates.map(([lon, lat]) => [lat, lon]),
        { color: ROUTE_COLORS[(f.rank - 1) % ROUTE_COLORS.length], weight: f.rank === 1 ? 4 : 2.5, opacity: f.rank === 1 ? 0.95 : 0.7,
          dashArray: draft ? "10 6" : null })
        .bindTooltip(`Route ${f.rank}: ${fmt(f.score[key], 1)} dB, ${fmt(f.time_s, 0)} s${ch ? "<br>" + ch : ""}${sink}${binding}${draft ? "<br>Breaks a limit once rounded: not ready to publish" : ""}`)
        .addTo(OVER.routes);
    }
    if (r.closest) {
      const over = (r.closest.places || []).filter((p) => p.limit_db !== null && p.route_db > p.limit_db)
        .map((p) => `${p.name} ${fmt(p.route_db - p.limit_db)} dB over its limit`);
      L.polyline(r.closest.coordinates.map(([lon, lat]) => [lat, lon]), { color: "#b2182b", weight: 3, dashArray: "2 6" })
        .bindTooltip(`Breaks a limit: the nearest route to holding them<br>${esc(over.join("; "))}`)
        .addTo(OVER.routes);
    }
    const all = OVER.routes.getLayers();
    if (all.length) { map.fitBounds(L.featureGroup(all).getBounds().pad(0.1)); mapMessage(""); }
    const drafts = r.finalists.filter((f) => (f.version || "").startsWith("as searched")).map((f) => f.rank);
    addMsg("note", r.finalists.length
      ? `Route search: ${r.finalists.length} route${r.finalists.length > 1 ? "s" : ""} on the map (layer "${OVER_NAMES.routes}").` +
        (drafts.length ? ` Route ${drafts.join(" and ")} (dashed) breaks a limit once rounded: not ready to publish.` : "")
      : `Route search: ${esc(r.outcome || "no route found")}.${r.closest ? " The nearest one is dotted red on the map; it is not a route to fly." : ""}`);
  } catch (e) { addMsg("error", `Could not draw the route search: ${esc(e.message)}`); }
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
    if (!OVER.routes.getLayers().length)  // a route search's finalists are on the map: no hint over them
      mapMessage(state.runs.length ? (v.mode === "compare" ? "Choose two runs to compare." : "Choose a run to show its noise footprint.")
                                   : "Ask the assistant for an analysis; its noise footprints appear here.");
    $("#results-title").textContent = "Results";
    $("#results-body").innerHTML = `<p class="hint">Results appear here when a run is shown.</p>`;
    drawProfile([]);
    if (state.scenarioPlaces && state.scenarioPlaces.features.length && !OVER.routes.getLayers().length)
      map.fitBounds(L.geoJSON(state.scenarioPlaces).getBounds().pad(0.15));
    return;
  }
  if (v.mode === "single") await renderSingle(v.a, seq); else await renderCompare(v.b, v.a, seq);
  if (state.tab !== "results") renderTab();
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
      const gj = await api(`/api/runs/${id}/footprint?metric=${encodeURIComponent(metric)}`);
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
  for (const p of ov.places || []) values[p.name] = { levels: placeValues(p, metric, (k) => `${k}_db`), lat: p.lat, lon: p.lon };
  const pl = drawPlaces(values, "level");
  await drawTrack(id, "#00b7c7", false);
  await drawFixes(id);
  loadTerrain(id);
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
  if (ov.places_error) h += `<div class="watch">${esc(ov.places_error)}</div>`;
  if (pl.length) {
    // A row for the levels over the whole run and one for each track's, where the place has them.
    const isLevel = (k) => k.endsWith("_db");
    const rows = pl.flatMap((p) => {
      const sets = [[null, p], ...Object.entries(p.by_track || {})].filter(([, x]) => Object.keys(x).some(isLevel));
      return (sets.length ? sets : [[null, p]]).map(([track, levels]) => ({ p, track, levels }));
    });
    const cols = [...new Set(rows.flatMap((r) => Object.keys(r.levels).filter(isLevel)))];
    h += `<table><tr><th>Place</th>${cols.map((c) => `<th>${c.replace("_db", "").toUpperCase()}, dB</th>`).join("")}</tr>` +
      rows.map(({ p, track, levels }) => (p.error && track === null ? placeError(p, cols.length)
        : `<tr><td>${placeName(p, track)}</td>${cols.map((c) => `<td>${fmt(levels[c])}</td>`).join("")}</tr>`)).join("") + `</table>`;
  } else if (!ov.places_error) {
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
      const gj = await api(`/api/difference?base=${base}&alt=${alt}&metric=${encodeURIComponent(metric)}`);
      if (seq !== state.renderSeq) return;
      const edges = gj.meta.edges;
      const dl = addLayer(L.geoJSON(gj, { style: (f) => ({ weight: 0.3, color: "#000", opacity: 0.2,
        fillColor: DIFF_COLORS[edges.indexOf(f.properties.low)] || "#999", fillOpacity: f.properties.low === -1 ? 0.06 : 0.6 }),
        onEachFeature: (f, l) => l.bindTooltip(`change ${f.properties.low} to ${f.properties.high} dB`) }));
      if (dl.getLayers().length) bounds = dl.getBounds();
      const label = (i) => (i === 0 ? `below ${edges[1]}` : i === edges.length - 2 ? `above ${edges[i]}` : `${edges[i]} to ${edges[i + 1]}`);
      $("#legend").style.display = "";
      const other = gj.meta.alternative_metric;
      $("#legend").innerHTML = `<b>${metric.toUpperCase()} change, dB</b><br>` +
        (other !== metric ? `${esc(trackOf(other))} minus ${esc(trackOf(metric))}<br>` : "") + `blue quieter, red louder<br>` +
        DIFF_COLORS.map((c, i) => `<i style="background:${c}"></i>${label(i)}`).reverse().join("<br>");
    } catch (e) { mapMessage(`No difference map: ${esc(e.message)}`); }
  } else if (!err) {
    mapMessage("At least one of these runs has no footprint; the place changes are on the labels and in the table.");
  }
  const values = {};
  for (const p of ((cmp || {}).places || {}).levels || []) {
    values[p.name] = { levels: placeValues(p, metric, (k) => k).map(([track, x]) => [track, x.change]) };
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
  const pairs = new Set((c.paired || []).map((p) => `${trackOf(p.alternative)} minus ${trackOf(p.base)}`));  // a level file and a place's track
  if (pairs.size) h += `<div class="watch">Compared as one track and its revision: ${esc([...pairs].join("; "))}</div>`;
  if (m && typeof m === "object" && m.energy_mean_db) {
    h += `<div class="kpis"><div class="kpi"><b class="${changeClass(m.energy_mean_db.change)}">${signed(m.energy_mean_db.change)} dB</b><span>energy-mean change</span></div>
      <div class="kpi"><b>${Math.round(100 * m.share_of_region_quieter_by_1db_or_more)}%</b><span>quieter by ≥ 1 dB</span></div>
      <div class="kpi"><b>${Math.round(100 * m.share_of_region_louder_by_1db_or_more)}%</b><span>louder by ≥ 1 dB</span></div></div>`;
  }
  const pl = (c.places || {}).levels || [];
  for (const [side, e] of Object.entries((c.places || {}).errors || {}))
    h += `<div class="watch">${esc(side === "base" ? ra.name : rb.name)}: ${esc(e)}</div>`;
  if (pl.length) {
    h += `<table><tr><th>Place</th><th>${esc(ra.name)}</th><th>${esc(rb.name)}</th><th>Change, dB</th></tr>` + pl.map((p) => {
      if (p.error) return placeError(p, 3);
      const found = placeValues(p, metric.split(":")[0], (k) => k);  // every track's, whichever the map shows
      return (found.length ? found : [[null, {}]]).map(([track, x]) =>
        `<tr><td>${placeName(p, track)}</td><td>${fmt(x.base)}</td><td>${fmt(x.alternative)}</td><td class="${changeClass(x.change)}">${signed(x.change)}</td></tr>`).join("");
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

// ---------- tabs: weather, aircraft limits, site data ----------
state.tab = "results";
state.tabSeq = 0;
document.querySelectorAll(".tabs button").forEach((b) => { b.onclick = () => showTab(b.dataset.tab); });
function tabRun() { return state.view.a; }  // in compare mode, the alternative
function showTab(tab) {
  state.tab = tab;
  document.querySelectorAll(".tabs button").forEach((b) => b.classList.toggle("active", b.dataset.tab === tab));
  $("#results-body").hidden = tab !== "results";
  $("#tab-body").hidden = tab === "results";
  if (tab !== "results") renderTab();
}
async function renderTab() {
  const id = tabRun(), seq = ++state.tabSeq;
  const body = $("#tab-body");
  if (state.tab === "gis") { body.innerHTML = await gisHtml(id); bindLayerBoxes(); return; }
  if (!id) { body.innerHTML = `<p class="hint">Choose a run to see its ${state.tab === "weather" ? "weather" : "aircraft limits"}.</p>`; return; }
  body.innerHTML = `<p class="hint">Loading…</p>`;
  try {
    if (state.tab === "weather") {
      const w = await api(`/api/runs/${id}/weather${state.scenario ? "?scenario=" + encodeURIComponent(state.scenario) : ""}`);
      if (seq !== state.tabSeq) return;
      body.innerHTML = weatherHtml(w);
      if (w.profile) plotWeather(w.profile);
    } else if (state.tab === "limits") {
      body.innerHTML = `<p class="hint">Loading the vehicle, the database and the flight check of this run's track…</p>`;
      const lim = await api(`/api/runs/${id}/limits`);
      if (seq !== state.tabSeq) return;
      body.innerHTML = limitsHtml(lim);
      plotEnvelope(lim, id);
    }
  } catch (e) { body.innerHTML = `<p class="msg error">${esc(e.message)}</p>`; }
}
const kv = (rows) => `<table class="kv">${rows.filter((r) => r[1] !== null && r[1] !== undefined && r[1] !== "").map(([k, v]) => `<tr><td>${k}</td><td>${v}</td></tr>`).join("")}</table>`;

function weatherHtml(w) {
  const s = w.surface || {}, g = w.ground || {}, wd = w.wind;
  const arrow = wd ? `<span class="wind-arrow" style="transform: rotate(${wd.from_deg + 180}deg)" title="blowing toward ${(wd.from_deg + 180) % 360}°">&#8593;</span>` : "";
  let h = `<div class="panel-grid"><div><h2>Air used by the run</h2>` + kv([
    ["Temperature", s.temperature_C !== null ? `${fmt(s.temperature_C)} °C` : null], ["Relative humidity", s.humidity_percent !== null ? `${fmt(s.humidity_percent, 0)} %` : null],
    ["Pressure", s.pressure_kPa !== null ? `${fmt(s.pressure_kPa, 2)} kPa` : null], ["From", esc(s.source)],
    ["Wind", wd ? `${arrow} ${fmt(wd.speed_kt, 0)} kt from ${fmt(wd.from_deg, 0)}° at ${fmt(wd.height_m, 0)} m` : "calm"],
    ["Refraction (sound bending)", wd ? esc(wd.refraction) : "none"], ["Stability", wd ? esc(wd.stability) : null]]);
  h += `<h2>Ground</h2>` + kv([["Ground effect", g.ground_effect ? "on" : "off"], ["Flow resistivity", g.ground_effect ? `${g.flow_resistance_kPa_s_m2} kPa s/m²` : null],
    ["Roughness", g.roughness ? `${g.roughness} ${g.units}` : null], ["Terrain", g.terrain ? esc(g.terrain) : "flat (no --terrain)"],
    ["Ground elevation", `${fmt(g.ground_elevation, 1)} ${g.units} MSL`]]);
  h += (w.notes || []).map((n) => `<p class="hint">${esc(n)}</p>`).join("") + `</div><div>`;
  h += w.profile ? `<h2>Profile with height</h2><div id="wx-plot" class="small-plot"></div>` : `<p class="hint">No profile with height: the air is uniform.</p>`;
  h += `</div></div>`;
  if (w.climatology) h += `<details class="more" open><summary>Site climatology (site sheet)</summary><div class="md-block">${md(w.climatology.replace(/^## .*\n/, ""))}</div></details>`;
  return h;
}
function plotWeather(p) {
  if (typeof Plotly === "undefined") return;
  const zft = p.height_m.map((z) => z / 0.3048);
  const traces = [];
  if (p.wind_kt) traces.push({ x: p.wind_kt, y: zft, name: "wind, kt", mode: "lines", line: { color: "#2f5fb3" } });
  if (p.temperature_C) traces.push({ x: p.temperature_C, y: zft, name: "temperature, °C", mode: "lines", xaxis: "x2", line: { color: "#cf4446" } });
  const dark = window.matchMedia("(prefers-color-scheme: dark)").matches, grid = dark ? "#313744" : "#e3e6ec";
  Plotly.react("wx-plot", traces, { margin: { l: 50, r: 10, t: 30, b: 34 }, paper_bgcolor: "rgba(0,0,0,0)", plot_bgcolor: "rgba(0,0,0,0)",
    font: { size: 10, color: dark ? "#e6e9ef" : "#1d2330" }, legend: { orientation: "h", y: -0.25 },
    yaxis: { title: { text: "height, ft" }, type: "log", gridcolor: grid }, xaxis: { title: { text: "wind, kt" }, gridcolor: grid },
    xaxis2: { overlaying: "x", side: "top", title: { text: "°C", standoff: 2 }, showgrid: false } },
    { displaylogo: false, responsive: true, modeBarButtonsToRemove: ["lasso2d", "select2d"] });
}

function limitsHtml(lim) {
  const v = lim.vehicle, db = lim.database, fc = lim.flight_check;
  let h = `<div class="panel-grid"><div><h2>Aircraft (${esc(lim.vehicle_file || "no vehicle file")})</h2>`;
  if (v) h += kv([["Mass", `${fmt(v.mass_kg, 0)} kg`], ["Main rotor", `${fmt(v.main_rotor_radius_m, 2)} m radius, ${v.rotor_rpm} rpm`],
    ["Disc loading", `${fmt(v.disc_loading_N_m2, 0)} N/m²`], ["Takeoff power", v.takeoff_power_kW ? `${fmt(v.takeoff_power_kW, 0)} kW` : "not given"],
    ["Power-off rotor speed limit", v.power_off_rotor_limit_percent ? `${fmt(v.power_off_rotor_limit_percent, 0)} %` : "not given"],
    ["Rotor inertia", v.rotor_inertia_kg_m2 ? `${fmt(v.rotor_inertia_kg_m2, 0)} kg m² (estimate)` : "not given"],
    ["Vortex ring state, vertical descent", v.vortex_ring_sink_fpm ? `${v.vortex_ring_sink_fpm[0]}–${v.vortex_ring_sink_fpm[1]} ft/min sink near zero airspeed` : null]]);
  else h += `<p class="hint">The run gives no vehicle file, so the aircraft's limits are unknown.</p>`;
  h += `<h2>Flight check of this track</h2>`;
  if (!fc) h += `<p class="hint">Not checked: the run needs one WGS84 track and a vehicle file.</p>`;
  else if (fc.error) h += `<p class="msg error">${esc(fc.error)}</p>`;
  else {
    h += (fc.refused || []).map((l) => `<div class="refuse-line">${esc(l)}</div>`).join("");
    h += fc.cases.map((c) => `<div class="check-case"><b>In ${esc(c.wind)}</b>${c.lines.map((l) => `<div class="${/WARNING|near/.test(l) ? "warn-line" : ""}">${esc(l)}</div>`).join("")}</div>`).join("");
    h += `<p class="hint">Vortex ring margin: 1 is the boundary (refused inside it). Power and rotor speed are a low-order estimate that reads low in descents; an overspeed is a warning, not a refusal. Guidance: ${esc(lim.guidance)}.</p>`;
  }
  h += `</div><div><h2>Noise model envelope (${esc(db ? db.path.split("/").pop() : "no database")})</h2>`;
  if (db && db.ranges) {
    h += `<div id="env-plot" class="small-plot"></div>` + kv([["Stored conditions", `${db.spheres}`],
      ["Speed", `${fmt(db.ranges.approx_speed_kt[0], 0)}–${fmt(db.ranges.approx_speed_kt[1], 0)} kt`],
      ["Flight path angle", `${fmt(db.ranges.flight_path_angle_deg[0], 0)}° to ${fmt(db.ranges.flight_path_angle_deg[1], 0)}°`],
      ["Which are measured", esc(Object.entries(db.origin_counts || {}).map(([k, n]) => `${n} ${k}`).join(", "))]]);
    h += `<div class="watch">${esc(typeof lim.source_envelope === "string" ? lim.source_envelope : (lim.source_envelope || []).join(" "))}</div>`;
  } else if (db && db.error) h += `<p class="msg error">${esc(db.error)}</p>`;
  return h + `</div></div>`;
}
async function plotEnvelope(lim, id) {
  const db = lim.database;
  if (!db || !db.conditions || typeof Plotly === "undefined" || !$("#env-plot")) return;
  const traces = [{ x: db.conditions.map((c) => c.kt), y: db.conditions.map((c) => c.fpa), mode: "markers", name: "stored spheres",
    marker: { size: 6, color: "#888", symbol: "circle-open" } }];
  const p = await api(`/api/runs/${id}/profile`).catch(() => null);
  if (p) for (const s of p.series) traces.push({ x: s.speed_kt, y: s.flight_path_angle_deg, mode: "lines", name: "this run", line: { color: "#00b7c7", width: 2 } });
  const dark = window.matchMedia("(prefers-color-scheme: dark)").matches, grid = dark ? "#313744" : "#e3e6ec";
  Plotly.react("env-plot", traces, { margin: { l: 50, r: 10, t: 6, b: 34 }, paper_bgcolor: "rgba(0,0,0,0)", plot_bgcolor: "rgba(0,0,0,0)",
    font: { size: 10, color: dark ? "#e6e9ef" : "#1d2330" }, legend: { orientation: "h", y: -0.3 },
    xaxis: { title: { text: "speed, kt (approximate)" }, gridcolor: grid }, yaxis: { title: { text: "path angle, °" }, gridcolor: grid } },
    { displaylogo: false, responsive: true, modeBarButtonsToRemove: ["lasso2d", "select2d"] });
}

async function gisHtml(id) {
  const q = new URLSearchParams();
  if (state.scenario) q.set("scenario", state.scenario);
  if (id) q.set("run", id);
  const lay = await api(`/api/layers?${q}`).catch((e) => ({ notes: [e.message] }));
  const box = (k, extra = "") => `<label><input type="checkbox" data-layer="${k}" ${map.hasLayer(OVER[k]) ? "checked" : ""}> ${OVER_NAMES[k]}${extra}</label>`;
  let h = `<div class="panel-grid"><div><h2>Map layers</h2><div class="layer-list">`;
  h += lay.population ? box("population") : `<p class="hint">No population layer for ${esc(state.scenario || "this site")}.</p>`;
  h += box("relief") + box("landcover");
  h += lay.terrain ? box("terrain", ` <span class="hint">${esc(lay.terrain.file)}</span>`) : `<p class="hint">The run used no --terrain grid: the ground is a plane at the field elevation.</p>`;
  h += box("fixes") + `</div>`;
  h += `<p class="hint">Population and the run's terrain are what NICEOPS reads (population_exposure counts people inside each contour). The relief and land-cover layers are references: NICEOPS takes terrain only from a --terrain grid, and the ground's acoustic type as one flow resistivity per run, or per microphone with --ground_classes.</p>`;
  if (lay.ground_model) h += `<h2>Ground model in this run</h2>` + kv([["Ground effect", lay.ground_model.ground_effect ? "on" : "off"],
    ["Flow resistivity", `${lay.ground_model.flow_resistance_kPa_s_m2} kPa s/m² (225 grass, 650 soil, 10000 concrete)`],
    ["Ground classes", lay.ground_model.ground_classes ? esc(lay.ground_model.ground_classes) : "none"]]);
  h += `<h2>Population density, per km²</h2>` + POP_COLORS.map((c, i) => `<i style="display:inline-block;width:14px;height:10px;background:${c};border:1px solid #999"></i> ${i ? POP_EDGES[i - 1] : 0}${i < POP_EDGES.length ? "–" + POP_EDGES[i] : "+"}`).join("&nbsp; ");
  h += `</div><div>${lay.ground ? `<div class="md-block">${md(lay.ground)}</div>` : ""}</div></div>`;
  return h;
}
function bindLayerBoxes() {
  document.querySelectorAll("input[data-layer]").forEach((b) => {
    b.onchange = () => { const l = OVER[b.dataset.layer]; if (b.checked) { l.addTo(map); if (l === OVER.population) loadPopulation(); } else map.removeLayer(l); };
  });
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
// The procedure as a form: the start and one row per segment, each with the keys its type takes. Keys are
// written with their unit in the name, as the procedure format requires; keys the form does not list
// (another unit, say) are kept as they are.
const START_KEYS = [["lat", "lat"], ["lon", "lon"], ["alt_ft", "alt ft"], ["speed_kt", "speed kt"], ["course_deg", "course °"], ["ground_alt_ft", "ground ft"]];
const SEG_KEYS = {
  level: [["duration_s", "for s"], ["distance_ft", "or ft"]],
  climb: [["angle_deg", "angle °"], ["until_alt_ft", "to alt ft"], ["duration_s", "or for s"]],
  descent: [["angle_deg", "angle °"], ["until_alt_ft", "to alt ft"], ["duration_s", "or for s"]],
  speed: [["to_speed_kt", "to kt"], ["rate_kt_per_s", "kt/s"], ["angle_deg", "angle °"]],
  turn: [["bank_deg", "bank ° (+right)"], ["turn_deg", "turn °"], ["angle_deg", "angle °"]],
  hover: [["duration_s", "for s"]],
  direct_to: [["lat", "lat"], ["lon", "lon"], ["alt_ft", "alt ft"], ["bank_deg", "max bank °"]],
  track_to: [["lat", "lat"], ["lon", "lon"], ["alt_ft", "alt ft"], ["bank_deg", "max bank °"]],
};
const ed = { proc: null, mode: "form" };
function numOrText(v) { const n = Number(v); return v === "" ? undefined : Number.isFinite(n) ? n : v; }
function field(key, label, value, path) {
  return `<label>${esc(label)} <input data-path="${path}" data-key="${key}" value="${value ?? ""}"></label>`;
}
function renderForm() {
  const p = ed.proc;
  let h = `<h4>Start</h4><div class="seg-row">` + START_KEYS.map(([k, l]) => field(k, l, p.start[k], "start")).join("") +
    `<button data-pick="start" title="Click the map to place the start">pick on map</button></div><h4>Segments</h4>`;
  p.segments.forEach((sg, i) => {
    const keys = SEG_KEYS[sg.type] || [];
    const extra = Object.keys(sg).filter((k) => k !== "type" && !keys.some(([kk]) => kk === k));
    h += `<div class="seg-row"><span class="num">${i + 1}</span><select data-type="${i}">` +
      Object.keys(SEG_KEYS).map((t) => `<option ${t === sg.type ? "selected" : ""}>${t}</option>`).join("") + `</select>` +
      keys.map(([k, l]) => field(k, l, sg[k], i)).join("") + extra.map((k) => field(k, k, sg[k], i)).join("") +
      (sg.type === "direct_to" || sg.type === "track_to" ? `<button data-pick="${i}" title="Click the map to place the fix">pick on map</button>` : "") +
      `<button data-up="${i}" title="Move up">&#8593;</button><button data-del="${i}" title="Remove">&#10005;</button></div>`;
  });
  h += `<div class="seg-row"><button id="ed-add">Add segment</button></div>`;
  $("#ed-form").innerHTML = h;
  $("#ed-form").querySelectorAll("input").forEach((inp) => {
    inp.onchange = () => {
      const tgt = inp.dataset.path === "start" ? ed.proc.start : ed.proc.segments[+inp.dataset.path];
      const v = numOrText(inp.value.trim());
      if (v === undefined) delete tgt[inp.dataset.key]; else tgt[inp.dataset.key] = v;
    };
  });
  $("#ed-form").querySelectorAll("select[data-type]").forEach((sel) => {
    sel.onchange = () => { const i = +sel.dataset.type; ed.proc.segments[i] = { type: sel.value }; renderForm(); };
  });
  $("#ed-form").querySelectorAll("button[data-del]").forEach((b) => { b.onclick = () => { ed.proc.segments.splice(+b.dataset.del, 1); renderForm(); }; });
  $("#ed-form").querySelectorAll("button[data-up]").forEach((b) => {
    b.onclick = () => { const i = +b.dataset.up; if (i > 0) { const s = ed.proc.segments; [s[i - 1], s[i]] = [s[i], s[i - 1]]; renderForm(); } };
  });
  $("#ed-form").querySelectorAll("button[data-pick]").forEach((b) => { b.onclick = () => startPick(b.dataset.pick); });
  $("#ed-add").onclick = () => { ed.proc.segments.push({ type: "level", duration_s: 10 }); renderForm(); };
}
// Pick a point on the map for the start or a fix: the drawer stays open, the next click fills lat and lon.
function startPick(which) {
  $("#editor-status").textContent = "Click the map to place it (Esc cancels).";
  document.body.classList.add("picking");
  const done = () => { document.body.classList.remove("picking"); map.off("click", onClick); document.removeEventListener("keydown", onKey); };
  const onClick = (e) => {
    const tgt = which === "start" ? ed.proc.start : ed.proc.segments[+which];
    tgt.lat = +e.latlng.lat.toFixed(6); tgt.lon = +e.latlng.lng.toFixed(6);
    done(); renderForm(); $("#editor-status").textContent = `Placed at ${tgt.lat}, ${tgt.lon}.`;
    L.circleMarker(e.latlng, { radius: 5, color: "#c2410c" }).addTo(OVER.fixes);
  };
  const onKey = (e) => { if (e.key === "Escape") { done(); $("#editor-status").textContent = ""; } };
  map.on("click", onClick);
  document.addEventListener("keydown", onKey);
}
function setEditorMode(mode) {
  if (mode === ed.mode) return;
  if (mode === "form") {
    try { ed.proc = JSON.parse($("#editor-json").value); } catch (e) { $("#editor-status").textContent = "Not valid JSON: " + e.message; return; }
    renderForm();
  } else $("#editor-json").value = JSON.stringify(ed.proc, null, 2);
  ed.mode = mode;
  $("#ed-form").hidden = mode !== "form";
  $("#editor-json").hidden = mode !== "json";
  $("#ed-form-btn").classList.toggle("active", mode === "form");
  $("#ed-json-btn").classList.toggle("active", mode === "json");
}
$("#ed-form-btn").onclick = () => setEditorMode("form");
$("#ed-json-btn").onclick = () => setEditorMode("json");
function editedProcedure() {
  if (ed.mode === "json") { try { return JSON.parse($("#editor-json").value); } catch (e) { $("#editor-status").textContent = "Not valid JSON: " + e.message; return null; } }
  return ed.proc;
}
async function openEditor(id) {
  $("#ed-check").hidden = true;
  try {
    const p = await api(`/api/runs/${id}/procedure`);
    $("#editor").hidden = false;
    $("#editor-run").textContent = id;
    $("#editor").dataset.run = id;
    ed.proc = JSON.parse(JSON.stringify(p.procedure));
    ed.proc.segments = ed.proc.segments || [];
    ed.proc.start = ed.proc.start || {};
    ed.request = p.request;
    const w = (p.request.options || {}).wind;
    $("#ed-wind").value = Array.isArray(w) ? w[0] : (w || "");
    ed.mode = "json"; setEditorMode("form");
    $("#editor-status").textContent = "";
  } catch (e) { $("#editor").hidden = false; $("#ed-form").innerHTML = ""; $("#editor-status").textContent = `Cannot edit ${id}: ${e.message}`; }
}
$("#editor-close").onclick = () => { $("#editor").hidden = true; };
$("#check-btn").onclick = async () => {
  const proc = editedProcedure();
  if (!proc) return;
  $("#editor-status").textContent = "Flying and checking…";
  const req = ed.request || {};
  const only = (v) => (Array.isArray(v) && v.length === 1 ? v[0] : typeof v === "string" ? v : null);
  try {
    const r = await api("/api/procedure/check", { method: "POST", body: JSON.stringify({ procedure: proc,
      vehicle: only(req.vehicle), database: only(req.database),
      wind: $("#ed-wind").value.trim() || null }) });
    $("#ed-check").hidden = false;
    $("#ed-check").textContent = (r.output || []).join("\n");
    $("#editor-status").textContent = r.refused ? "Refused: see the check below." : "Checked: see below.";
  } catch (e) { $("#editor-status").textContent = e.message; }
};
$("#rerun-btn").onclick = async () => {
  const proc = editedProcedure();
  if (!proc) return;
  $("#editor-status").textContent = "Flying and running…";
  try {
    const base = $("#editor").dataset.run;
    const r = await api(`/api/sessions/${state.sid}/actions/rerun`, { method: "POST", body: JSON.stringify({ run_id: base, procedure: proc, wind: $("#ed-wind").value.trim() || null }) });
    if (r.status === "running" && r.job_id) {
      $("#editor-status").textContent = "A long run: it goes on in the background, and its footprint is shown when it ends.";
      state.rerunJob = r.job_id;
      jobSeen[r.job_id] ??= "running";
      followJobs();
      return;
    }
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
    setStatus("");  // the last conversation may have ended in the middle of a call, whose job goes on
    $("#send").disabled = false;
    followJobs();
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
  followJobs();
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
