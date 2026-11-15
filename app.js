"use strict";

// ---- Data sources -------------------------------------------------------
// Each source turns (lat, lon, radius in nm) into a URL and a parser that
// returns aircraft in one common shape. The first three share the readsb
// JSON format; OpenSky has its own.

const M_TO_FT = 3.28084, MS_TO_KT = 1.94384, NM_PER_DEG = 60;

function parseReadsb(d) {
  return (d.ac || d.aircraft || [])
    .filter(a => a.lat != null && a.lon != null)
    .map(a => ({
      hex: a.hex,
      callsign: (a.flight || "").trim(),
      reg: a.r || "",
      type: a.t || "",
      lat: a.lat, lon: a.lon,
      alt: a.alt_baro === "ground" ? 0 : a.alt_baro ?? a.alt_geom ?? null,
      ground: a.alt_baro === "ground",
      speed: a.gs ?? null,
      track: a.track ?? a.true_heading ?? null,
      vrate: a.baro_rate ?? a.geom_rate ?? null,
      squawk: a.squawk || "",
    }));
}

function parseOpenSky(d) {
  return (d.states || [])
    .filter(s => s[5] != null && s[6] != null)
    .map(s => ({
      hex: s[0],
      callsign: (s[1] || "").trim(),
      reg: "", type: "",
      lat: s[6], lon: s[5],
      alt: s[8] ? 0 : s[7] != null ? Math.round(s[7] * M_TO_FT) : null,
      ground: !!s[8],
      speed: s[9] != null ? Math.round(s[9] * MS_TO_KT) : null,
      track: s[10],
      vrate: s[11] != null ? Math.round(s[11] * M_TO_FT * 60) : null,
      squawk: s[14] || "",
    }));
}

// None of these currently allow a page on another site to read their
// responses, so in practice requests go through the relay (see relay/worker.js).
// Direct requests are still tried when no relay is set, in case that changes.
const SOURCES = [
  { name: "airplanes.live", site: "https://airplanes.live", every: 5, directOnly: true,
    url: (la, lo, r) => `https://api.airplanes.live/v2/point/${la}/${lo}/${r}`, parse: parseReadsb },
  { name: "adsb.lol", site: "https://adsb.lol", every: 5,
    url: (la, lo, r) => `https://api.adsb.lol/v2/point/${la}/${lo}/${r}`, parse: parseReadsb },
  { name: "adsb.fi", site: "https://adsb.fi", every: 5,
    url: (la, lo, r) => `https://opendata.adsb.fi/api/v3/lat/${la}/lon/${lo}/dist/${r}`, parse: parseReadsb },
  // Anonymous OpenSky access is capped at 400 requests a day, so poll slowly.
  { name: "OpenSky Network", site: "https://opensky-network.org", every: 30,
    url: (la, lo, r) => {
      const dLat = r / NM_PER_DEG, dLon = dLat / Math.max(0.2, Math.cos(la * Math.PI / 180));
      return `https://opensky-network.org/api/states/all?lamin=${la - dLat}&lamax=${+la + dLat}&lomin=${lo - dLon}&lomax=${+lo + dLon}`;
    }, parse: parseOpenSky },
];

// ---- State --------------------------------------------------------------

const $ = id => document.getElementById(id);
const store = {
  get(k, fallback) { try { return JSON.parse(localStorage.getItem(k)) ?? fallback; } catch { return fallback; } },
  set(k, v) { try { localStorage.setItem(k, JSON.stringify(v)); } catch { /* private mode */ } },
};

const relay = () => (store.get("relay", "") || RELAY_URL).trim();
let sourceIdx = 0;
let aircraft = [];
let selected = null;
let timer = null;
let inFlight = false;
let airport = AIRPORTS.find(a => a[0] === store.get("airport", "KJFK")) || AIRPORTS[0];
const markers = new Map();

// ---- Map ----------------------------------------------------------------

const map = L.map("map", { zoomControl: false, attributionControl: false, worldCopyJump: true })
  .setView([airport[2], airport[3]], 9);
// OpenStreetMap's standard tiles need no key; style.css darkens them.
L.tileLayer("https://tile.openstreetmap.org/{z}/{x}/{y}.png", { maxZoom: 14 }).addTo(map);
L.control.attribution({ position: "topleft", prefix: false })
  .addAttribution('© <a href="https://www.openstreetmap.org/copyright" target="_blank" rel="noopener">OpenStreetMap</a>').addTo(map);

const airportLayer = L.layerGroup().addTo(map);
for (const a of AIRPORTS) {
  L.circleMarker([a[2], a[3]], { radius: 4, color: "#4cc2ff", weight: 1, fillOpacity: 0.3 })
    .bindTooltip(a[0]).on("click", () => setAirport(a)).addTo(airportLayer);
}

function altColor(p) {
  if (p.ground) return "#8b9bb0";
  if (p.alt == null) return "#e6edf3";
  // Orange near the ground, through green, to violet at cruise altitude.
  const hue = 30 + Math.min(1, Math.max(0, p.alt / 40000)) * 250;
  return `hsl(${hue} 90% 62%)`;
}

function planeIcon(p) {
  const sel = selected === p.hex ? " sel" : "";
  return L.divIcon({
    className: "plane" + sel, iconSize: [26, 26], iconAnchor: [13, 13],
    html: `<svg width="26" height="26" viewBox="0 0 24 24" style="transform:rotate(${p.track ?? 0}deg)">
      <path fill="${altColor(p)}" stroke="#000" stroke-width=".6" d="M12 2c.7 0 1.2.9 1.2 2v5.2l7.8 4.6v1.9l-7.8-2.4v4.6l2.3 1.7V21L12 20.1 8.500 21v-1.400l2.300-1.700v-4.600L3 15.700v-1.900l7.800-4.600V4c0-1.100.500-2 1.200-2z"/></svg>`,
  });
}

function drawPlanes() {
  const seen = new Set();
  for (const p of aircraft) {
    seen.add(p.hex);
    let m = markers.get(p.hex);
    if (!m) {
      m = L.marker([p.lat, p.lon], { icon: planeIcon(p) }).on("click", () => select(p.hex)).addTo(map);
      m.bindTooltip("", { direction: "top", offset: [0, -10] });
      markers.set(p.hex, m);
    } else {
      m.setLatLng([p.lat, p.lon]).setIcon(planeIcon(p));
    }
    m.setTooltipContent(p.callsign || p.reg || p.hex.toUpperCase());
    m.setZIndexOffset(selected === p.hex ? 1000 : 0);
  }
  for (const [hex, m] of markers) if (!seen.has(hex)) { m.remove(); markers.delete(hex); }
}

// ---- Panel --------------------------------------------------------------

const esc = s => String(s).replace(/[&<>"]/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
const fmt = (v, unit) => v == null ? "—" : `${Math.round(v).toLocaleString()} ${unit}`;
const label = p => p.callsign || p.reg || p.hex.toUpperCase();
const EMERGENCY = { "7500": "Hijack", "7600": "Radio failure", "7700": "Emergency" };

function distNm(p) {
  const c = map.getCenter(), rad = Math.PI / 180;
  const dLat = (p.lat - c.lat) * rad, dLon = (p.lon - c.lng) * rad;
  const h = Math.sin(dLat / 2) ** 2 + Math.cos(c.lat * rad) * Math.cos(p.lat * rad) * Math.sin(dLon / 2) ** 2;
  return 2 * 3440.065 * Math.asin(Math.sqrt(h));
}

function drawList() {
  const rows = aircraft.map(p => ({ p, d: distNm(p) })).sort((a, b) => a.d - b.d).slice(0, 80);
  $("list").innerHTML = rows.length ? rows.map(({ p, d }) => `
    <li data-hex="${esc(p.hex)}" class="${selected === p.hex ? "sel" : ""}">
      <span class="cs">${esc(label(p))}</span>
      <span class="meta">${esc(p.type || "")} ${p.ground ? "on ground" : fmt(p.alt, "ft")} · ${fmt(p.speed, "kt")}</span>
      <span class="dist">${d.toFixed(0)} nm</span>
    </li>`).join("") : `<li class="empty">No aircraft in view.</li>`;
}

function drawDetail() {
  const p = aircraft.find(a => a.hex === selected);
  const el = $("detail");
  el.hidden = !p;
  if (!p) return;
  const emerg = EMERGENCY[p.squawk];
  el.innerHTML = `
    <button class="x" aria-label="Close">×</button>
    <h2>${esc(label(p))}</h2>
    <dl>
      <div><dt>Altitude</dt><dd>${p.ground ? "Ground" : fmt(p.alt, "ft")}</dd></div>
      <div><dt>Speed</dt><dd>${fmt(p.speed, "kt")}</dd></div>
      <div><dt>Heading</dt><dd>${p.track == null ? "—" : Math.round(p.track) + "°"}</dd></div>
      <div><dt>Vertical</dt><dd>${fmt(p.vrate, "fpm")}</dd></div>
      <div><dt>Type</dt><dd>${esc(p.type || "—")}</dd></div>
      <div><dt>Reg</dt><dd>${esc(p.reg || "—")}</dd></div>
      <div><dt>Squawk</dt><dd class="${emerg ? "emerg" : ""}">${esc(p.squawk || "—")}${emerg ? " · " + emerg : ""}</dd></div>
      <div><dt>ICAO hex</dt><dd>${esc(p.hex.toUpperCase())}</dd></div>
    </dl>`;
}

function select(hex) {
  selected = selected === hex ? null : hex;
  drawPlanes(); drawList(); drawDetail();
  if (selected) { showTab("traffic"); $("panel").classList.remove("closed"); }
}

$("list").addEventListener("click", e => {
  const li = e.target.closest("li[data-hex]");
  if (!li) return;
  select(li.dataset.hex);
  const p = aircraft.find(a => a.hex === selected);
  if (p) map.panTo([p.lat, p.lon]);
});
$("detail").addEventListener("click", e => { if (e.target.closest(".x")) select(selected); });

function showTab(name) {
  for (const b of document.querySelectorAll("#tabs button")) b.classList.toggle("on", b.dataset.tab === name);
  for (const s of document.querySelectorAll(".tab")) s.classList.toggle("on", s.id === name);
}
$("tabs").addEventListener("click", e => {
  if (!e.target.dataset.tab) return;
  showTab(e.target.dataset.tab);
  $("panel").classList.remove("closed");
});
$("toggle").addEventListener("click", () => $("panel").classList.toggle("closed"));

$("sources").innerHTML = SOURCES.map(s => `<li><a href="${s.site}" target="_blank" rel="noopener">${s.name}</a></li>`).join("");

// ---- Polling ------------------------------------------------------------

function setStatus(text, err) { $("status").textContent = text; $("status").classList.toggle("err", !!err); }

function viewQuery() {
  const c = map.getCenter(), b = map.getBounds();
  const r = Math.min(250, Math.max(5, Math.ceil(map.distance(c, b.getNorthEast()) / 1852)));
  return [c.lat.toFixed(4), c.lng.toFixed(4), r];
}

async function fetchFrom(src) {
  const ctl = new AbortController();
  const t = setTimeout(() => ctl.abort(), 10000);
  try {
    const target = src.url(...viewQuery());
    const url = relay() ? `${relay()}?url=${encodeURIComponent(target)}` : target;
    const res = await fetch(url, { signal: ctl.signal });
    if (!res.ok) throw new Error(`HTTP ${res.status}`);
    return src.parse(await res.json());
  } finally { clearTimeout(t); }
}

async function poll() {
  clearTimeout(timer);
  if (embedded() || document.hidden || inFlight) return;
  inFlight = true;
  let ok = false;
  // Stay on the source that last worked; on failure walk through the others.
  for (let i = 0; i < SOURCES.length && !ok; i++) {
    const idx = (sourceIdx + i) % SOURCES.length;
    if (relay() && SOURCES[idx].directOnly) continue;
    try {
      aircraft = await fetchFrom(SOURCES[idx]);
      sourceIdx = idx;
      ok = true;
    } catch (e) { console.warn(`${SOURCES[idx].name} failed:`, e.message); }
  }
  inFlight = false;
  if (embedded()) return; // switched to the embedded map while this was loading
  if (ok) {
    setStatus(`${aircraft.length} aircraft · ${SOURCES[sourceIdx].name}`);
    drawPlanes(); drawList(); drawDetail();
  } else {
    setStatus("Plane data unreachable — retrying", true);
  }
  timer = setTimeout(poll, (ok ? SOURCES[sourceIdx].every : 15) * 1000);
}

let moveTimer;
map.on("moveend", () => { if (embedded()) return; drawList(); clearTimeout(moveTimer); moveTimer = setTimeout(poll, 1200); });
document.addEventListener("visibilitychange", () => { if (!document.hidden) poll(); });

// ---- Airports and radio -------------------------------------------------

// ---- Embedded map -------------------------------------------------------
// Without a relay the app can't fetch plane data itself, so it shows
// adsb.lol's public tar1090 map in a frame instead. With a relay it draws
// its own map and traffic list.

const embedded = () => !relay();

function goTo(lat, lon, zoom) {
  map.setView([lat, lon], zoom);
  if (embedded()) {
    $("embed").src = `https://adsb.lol/?lat=${lat.toFixed(4)}&lon=${lon.toFixed(4)}&zoom=${zoom}&hideSidebar&hideButtons&mapDim=0.35`;
  }
}

function applyMode() {
  const on = embedded();
  document.body.classList.toggle("embedded", on);
  $("embed").hidden = !on;
  if (on) {
    clearTimeout(timer);
    aircraft = []; selected = null;
    drawPlanes(); drawDetail();
    $("list").innerHTML = `<li class="empty">Tap a plane on the map for its details. For a built-in traffic list here, add a relay in the About tab.</li>`;
    setStatus("Live map · adsb.lol");
    const c = map.getCenter();
    goTo(c.lat, c.lng, map.getZoom());
  } else {
    $("embed").removeAttribute("src");
    setStatus("Connecting…");
    poll();
  }
}

function setAirport(a, fly = true) {
  airport = a;
  store.set("airport", a[0]);
  $("airport").value = a[0];
  $("radio-title").textContent = `${a[1]} (${a[0]})`;
  $("liveatc").href = `https://www.liveatc.net/search/?icao=${a[0]}`;
  const url = store.get("streams", {})[a[0]] || "";
  $("stream-url").value = url;
  const player = $("player");
  if (player.getAttribute("src") !== url) { player.pause(); url ? player.setAttribute("src", url) : player.removeAttribute("src"); }
  if (fly) goTo(a[2], a[3], 9);
}

$("airport").innerHTML = AIRPORTS.map(a => `<option value="${a[0]}">${a[0]} — ${esc(a[1])}</option>`).join("");
$("airport").addEventListener("change", e => setAirport(AIRPORTS.find(a => a[0] === e.target.value)));

$("stream-form").addEventListener("submit", e => {
  e.preventDefault();
  const url = $("stream-url").value.trim();
  const streams = store.get("streams", {});
  url ? streams[airport[0]] = url : delete streams[airport[0]];
  store.set("streams", streams);
  const player = $("player");
  if (!url) { player.pause(); player.removeAttribute("src"); return; }
  player.src = url;
  player.play().catch(() => setStatus("Couldn't play that stream", true));
});

// Open LiveATC in a small companion window so the map stays in view.
$("liveatc").addEventListener("click", e => {
  if (window.open(e.currentTarget.href, "liveatc", "width=480,height=720")) e.preventDefault();
});

$("locate").addEventListener("click", () => {
  if (!navigator.geolocation) return setStatus("Location not available", true);
  navigator.geolocation.getCurrentPosition(
    pos => goTo(pos.coords.latitude, pos.coords.longitude, 10),
    () => setStatus("Location permission denied", true));
});

$("relay-url").value = store.get("relay", "") || RELAY_URL;
$("relay-form").addEventListener("submit", e => {
  e.preventDefault();
  store.set("relay", $("relay-url").value.trim().replace(/\/+$/, ""));
  applyMode();
});

setAirport(airport, false);
if (embedded() && matchMedia("(max-width: 799px)").matches) $("panel").classList.add("closed");
applyMode();
