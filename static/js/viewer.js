/* RNA Model Explorer: five-predictor family viewer.
 * PDB files are loaded on demand, source identifiers are read from REMARK SOURCE,
 * and all downloads preserve the original (untransformed) coordinates.
 */
"use strict";

const METHOD_NAMES = ["AF3", "Nucleo", "Mol1", "Boltz2", "OpenDDE v2"];
const METHOD_COLORS = { AF3: "#2563eb", Nucleo: "#d97706", Mol1: "#0f8b65", Boltz2: "#8b5cf6", "OpenDDE v2": "#db2777" };
const SEED_METHODS = new Set(["Mol1", "Boltz2", "OpenDDE v2"]);
const methodSlug = name => name.toLowerCase().replace(/ /g, "_");
const MODEL_COLORS = ["#4477AA", "#EE6677", "#228833", "#BB9944", "#66CCEE",
  "#AA3377", "#EE7733", "#332288", "#44AA99", "#882255", "#999933", "#117733"];

// Normalize only formatting differences known to exist in both outputs.
function normalizeId(value) {
  return String(value || "").trim().replace(/\.pdb(?:\.gz)?$/i, "")
    .replace(/[{}]/g, "").toUpperCase();
}

function sourceKey(source, family) {
  const id = normalizeId(source).replace(/^RF\d{5}__/, "");
  const match = id.match(/^(RF\d{5})(.+?_\d+-\d+)(?:_|$)/);
  if (match && match[1] === family) return family + ":" + match[2];
  return id && /^RF\d{5}/.test(id) && id.startsWith(family)
    ? family + ":ID:" + id : null;
}

// Extract RNA residues in coordinate-file order. Unknown ATOM residues are
// retained as unknowns, rather than silently dropping them from sequence checks.
function extractRNA(pdb) {
  const residues = new Map();
  for (const line of pdb.split(/\r?\n/)) {
    if (!line.startsWith("ATOM  ") && !line.startsWith("HETATM")) continue;
    const raw = line.slice(17, 20).trim();
    if (line.startsWith("HETATM") && !/^[ACGUN]$/.test(raw)) continue;
    const key = line.slice(21, 27);
    const base = /^[ACGUN]$/.test(raw) ? raw : "N";
    if (!residues.has(key)) {
      residues.set(key, { base, chain: line.slice(21, 22), coord: null, alt: "" });
    }
    const residue = residues.get(key);
    if (residue.base !== base) residue.base = "N";
    const atom = line.slice(12, 16).trim();
    const alt = line.slice(16, 17).trim();
    if ((atom === "C4'" || atom === "C4*") && (!alt || alt === "A")) {
      const coord = [30, 38, 46].map(i => Number.parseFloat(line.slice(i, i + 8)));
      if (coord.every(Number.isFinite) && (!residue.coord || !alt)) {
        residue.coord = coord;
        residue.alt = alt;
      }
    }
  }
  return [...residues.values()];
}

function parseRepresentatives(pdb, method, family) {
  const models = [];
  let lines = [], source = "", pending = "", inside = false, ptm = null, sampleKey = null;
  function save() {
    if (!lines.some(line => /^(ATOM  |HETATM)/.test(line))) {
      lines = [];
      ptm = null; sampleKey = null;
      return;
    }
    if (SEED_METHODS.has(method) && !sampleKey) ptm = null;
    const remarks = SEED_METHODS.has(method)
      ? [source ? "REMARK SOURCE: " + source : "", "REMARK METHOD: " + methodSlug(method).toUpperCase(), "REMARK SEED: 1",
         sampleKey ? "REMARK SAMPLE_KEY: " + sampleKey : "", ptm !== null ? "REMARK PTM: " + ptm : ""].filter(Boolean).join("\n") + "\n"
      : "";
    const data = remarks + lines.join("\n") + "\nEND\n";
    const residues = extractRNA(data);
    const number = models.length + 1;
    const sequence = residues.map(r => r.base).join("");
    models.push({
      method, number, id: source || method + "_Representative_" + number,
      key: sourceKey(source, family), uid: method + ":" + number,
      length: residues.length, sequence, residues, ptm, sampleKey,
      chainCount: new Set(residues.map(r => r.chain)).size,
      pdb: data
    });
    lines = []; ptm = null; sampleKey = null;
  }
  for (const line of pdb.split(/\r?\n/)) {
    const remark = line.match(/^REMARK\s+SOURCE:\s*(.+)$/);
    if (remark) {
      if (inside) source = remark[1].trim();
      else pending = remark[1].trim();
      continue;
    }
    if (SEED_METHODS.has(method) && inside) {
      const pm = line.match(/^REMARK\s+PTM:\s*(\S+)\s*$/);
      if (pm) {
        const value = Number(pm[1]);
        ptm = Number.isFinite(value) && value >= 0 && value <= 1 ? value : null;
        continue;
      }
      const sm = line.match(/^REMARK\s+SAMPLE_KEY:\s*(1_\d+)\s*$/);
      if (sm) { sampleKey = sm[1]; continue; }
    }
    if (/^MODEL\s/.test(line)) {
      if (lines.length) save();
      source = pending; pending = ""; inside = true;
    } else if (line.startsWith("ENDMDL")) {
      save(); inside = false; source = "";
    } else if (/^(ATOM  |HETATM|TER\s|TER$|ANISOU|CONECT)/.test(line)) {
      if (!source && pending) { source = pending; pending = ""; }
      lines.push(line);
    }
  }
  if (lines.length) save();
  return models;
}

function identicalRNA(a, b) {
  return a.chainCount === 1 && b.chainCount === 1 &&
    /^[ACGU]+$/.test(a.sequence) && a.sequence === b.sequence;
}

function matchPairs(models, methods = METHOD_NAMES.filter(name => models.some(m => m.method === name))) {
  if (methods.length < 2) return { pairs: [], ambiguous: 0, mismatched: 0 };
  const groups = new Map();
  for (const model of models) {
    if (!model.key || !methods.includes(model.method)) continue;
    if (!groups.has(model.key)) groups.set(model.key, Object.fromEntries(methods.map(name => [name, []])));
    groups.get(model.key)[model.method].push(model);
  }
  const pairs = [];
  let ambiguous = 0, mismatched = 0;
  for (const [key, group] of groups) {
    if (methods.some(name => !group[name].length)) continue;
    if (methods.some(name => group[name].length !== 1)) { ambiguous++; continue; }
    const members = methods.map(name => group[name][0]);
    const reference = members[0];
    if (!members.slice(1).every(model => identicalRNA(reference, model))) { mismatched++; continue; }
    pairs.push({ key, members, reference,
      af3: members.find(m=>m.method==="AF3"), nucleo: members.find(m=>m.method==="Nucleo"),
      mol1: members.find(m=>m.method==="Mol1") });
  }
  return { pairs, ambiguous, mismatched };
}

// Alignment functions: sequence-guided C4' fit, retained from the existing
// implementation with a stable symmetric eigenvalue solver.
function alignSequences(a, b) {

  const n = a.length;
  const m = b.length;

  const score = Array.from(
    { length: n + 1 },
    () => new Int32Array(m + 1)
  );

  const gap = -2;
  const match = 2;
  const mismatch = -1;

  for (let i = 0; i <= n; i++) {
    score[i][0] = i * gap;
  }

  for (let j = 0; j <= m; j++) {
    score[0][j] = j * gap;
  }

  for (let i = 1; i <= n; i++) {

    for (let j = 1; j <= m; j++) {

      const s = a[i - 1].base === b[j - 1].base
        ? match
        : mismatch;

      score[i][j] = Math.max(
        score[i - 1][j - 1] + s,
        score[i - 1][j] + gap,
        score[i][j - 1] + gap
      );
    }
  }

  const pairs = [];

  let i = n;
  let j = m;

  while (i > 0 || j > 0) {

    if (i > 0 && j > 0) {

      const s = a[i - 1].base === b[j - 1].base
        ? match
        : mismatch;

      if (
        score[i][j] ===
        score[i - 1][j - 1] + s
      ) {

        pairs.push([i - 1, j - 1]);

        i--;
        j--;

        continue;
      }
    }

    if (
      i > 0 &&
      score[i][j] === score[i - 1][j] + gap
    ) {
      i--;
    } else {
      j--;
    }
  }

  return pairs.reverse();
}


// ============================================================
// Coordinate centroid
// ============================================================

function centroid(points) {

  const center = [0, 0, 0];

  for (const p of points) {

    center[0] += p[0];
    center[1] += p[1];
    center[2] += p[2];
  }

  return center.map(x => x / points.length);
}


// ============================================================
// Optimal quaternion rotation
// ============================================================

function calculateRotation(mobile, target) {

  const cm = centroid(mobile);
  const ct = centroid(target);

  const H = [
    [0, 0, 0],
    [0, 0, 0],
    [0, 0, 0]
  ];

  for (let k = 0; k < mobile.length; k++) {

    const p = mobile[k].map(
      (x, i) => x - cm[i]
    );

    const q = target[k].map(
      (x, i) => x - ct[i]
    );

    for (let i = 0; i < 3; i++) {

      for (let j = 0; j < 3; j++) {

        H[i][j] += p[i] * q[j];
      }
    }
  }

  const [
    [Sxx, Sxy, Sxz],
    [Syx, Syy, Syz],
    [Szx, Szy, Szz]
  ] = H;

  const N = [

    [
      Sxx + Syy + Szz,
      Syz - Szy,
      Szx - Sxz,
      Sxy - Syx
    ],

    [
      Syz - Szy,
      Sxx - Syy - Szz,
      Sxy + Syx,
      Szx + Sxz
    ],

    [
      Szx - Sxz,
      Sxy + Syx,
      -Sxx + Syy - Szz,
      Syz + Szy
    ],

    [
      Sxy - Syx,
      Szx + Sxz,
      Syz + Szy,
      -Sxx - Syy + Szz
    ]
  ];

  // Jacobi diagonalization of the symmetric quaternion matrix.
  // Unlike fixed-count power iteration this also handles nearly tied eigenvalues.
  const V = Array.from({length: 4}, (_, i) =>
    Array.from({length: 4}, (_, j) => i === j ? 1 : 0));
  const scale = Math.max(...N.flat().map(Math.abs));
  for (let sweep = 0; sweep < 100; sweep++) {
    let p = 0, q = 1;
    for (let i = 0; i < 4; i++) {
      for (let j = i + 1; j < 4; j++) {
        if (Math.abs(N[i][j]) > Math.abs(N[p][q])) { p = i; q = j; }
      }
    }
    if (Math.abs(N[p][q]) <= 1e-14 * scale) break;
    const phi = 0.5 * Math.atan2(2 * N[p][q], N[q][q] - N[p][p]);
    const c = Math.cos(phi), s = Math.sin(phi);
    const app = N[p][p], aqq = N[q][q], apq = N[p][q];
    for (let k = 0; k < 4; k++) {
      if (k !== p && k !== q) {
        const kp = N[k][p], kq = N[k][q];
        N[k][p] = N[p][k] = c * kp - s * kq;
        N[k][q] = N[q][k] = s * kp + c * kq;
      }
      const vp = V[k][p], vq = V[k][q];
      V[k][p] = c * vp - s * vq;
      V[k][q] = s * vp + c * vq;
    }
    N[p][p] = c*c*app - 2*s*c*apq + s*s*aqq;
    N[q][q] = s*s*app + 2*s*c*apq + c*c*aqq;
    N[p][q] = N[q][p] = 0;
  }
  let best = 0;
  for (let i = 1; i < 4; i++) if (N[i][i] > N[best][best]) best = i;
  const bestQ = V.map(row => row[best]);

  const [w, x, y, z] = bestQ;

  const R = [

    [
      1 - 2 * (y*y + z*z),
      2 * (x*y - z*w),
      2 * (x*z + y*w)
    ],

    [
      2 * (x*y + z*w),
      1 - 2 * (x*x + z*z),
      2 * (y*z - x*w)
    ],

    [
      2 * (x*z - y*w),
      2 * (y*z + x*w),
      1 - 2 * (x*x + y*y)
    ]
  ];

  return {
    rotation: R,
    mobileCenter: cm,
    targetCenter: ct
  };
}


// ============================================================
// Transform one coordinate
// ============================================================

function transformCoordinate(coord, fit) {

  const p = coord.map(
    (x, i) => x - fit.mobileCenter[i]
  );

  return fit.rotation.map(
    (row, i) =>
      row.reduce(
        (sum, value, j) => sum + value * p[j],
        0
      ) + fit.targetCenter[i]
  );
}


// ============================================================
// Calculate RMSD after superposition
// ============================================================

function calculateRMSD(mobile, target, fit) {

  let sum = 0;

  for (let i = 0; i < mobile.length; i++) {

    const p = transformCoordinate(mobile[i], fit);

    for (let j = 0; j < 3; j++) {

      sum += (p[j] - target[i][j]) ** 2;
    }
  }

  return Math.sqrt(sum / mobile.length);
}


// ============================================================
// Apply transformation to entire PDB
// ============================================================

function transformPDB(pdb, fit) {

  return pdb.split(/\r?\n/).map(line => {

    if (line.startsWith("ANISOU")) return "";
    if (
      !line.startsWith("ATOM  ") &&
      !line.startsWith("HETATM")
    ) {
      return line;
    }

    const coord = [
      parseFloat(line.slice(30, 38)),
      parseFloat(line.slice(38, 46)),
      parseFloat(line.slice(46, 54))
    ];

    if (!coord.every(Number.isFinite)) {
      throw new Error("Invalid atom coordinates");
    }

    const transformed = transformCoordinate(
      coord,
      fit
    );

    const fields = transformed.map(x => x.toFixed(3).padStart(8, " "));
    if (fields.some(x => x.length !== 8)) throw new Error("PDB coordinate overflow");
    const xyz = fields.join("");

    return (
      line.slice(0, 30) +
      xyz +
      line.slice(54)
    );

  }).join("\n");
}



// Three non-collinear coordinates are required for an unambiguous rotation.
function nonCollinear(points) {
  if (points.length < 3) return false;
  const p = points[0];
  const vectors = points.map(q => q.map((x, i) => x - p[i]));
  const v = vectors.reduce((a,b) => Math.hypot(...a) >= Math.hypot(...b) ? a : b);
  const norm = Math.hypot(...v);
  if (norm < 1e-8) return false;
  return vectors.some(w => Math.hypot(v[1]*w[2]-v[2]*w[1],
    v[2]*w[0]-v[0]*w[2], v[0]*w[1]-v[1]*w[0]) > 1e-8 * norm * norm);
}

const alignmentCache = new Map();
function fitRepresentative(mobile, target) {
  const key = mobile.uid + "->" + target.uid;
  if (alignmentCache.has(key)) return alignmentCache.get(key);
  let result;
  const fail = (matched, reason) => ({ aligned: false, matched, reason });
  if (mobile.chainCount !== 1 || target.chainCount !== 1) {
    result = fail(0, "Alignment requires a single RNA chain in each model.");
  } else {
    const same = identicalRNA(mobile, target);
    const pairs = same ? mobile.residues.map((_, i) => [i, i])
      : alignSequences(mobile.residues, target.residues);
    const a = [], b = [];
    for (const [i,j] of pairs) {
      const x = mobile.residues[i].coord, y = target.residues[j].coord;
      if (x && y) { a.push(x); b.push(y); }
    }
    if (!nonCollinear(a) || !nonCollinear(b)) {
      result = fail(a.length, "Too few non-collinear corresponding C4′ atoms.");
    } else {
      try {
        const fit = calculateRotation(a, b);
        const rmsd = calculateRMSD(a, b, fit);
        if (!Number.isFinite(rmsd)) throw new Error("Non-finite fit");
        result = { aligned: true, matched: a.length, rmsd,
          mobileCoverage: a.length / mobile.length,
          targetCoverage: b.length / target.length,
          pdb: mobile.uid === target.uid ? mobile.pdb : transformPDB(mobile.pdb, fit) };
      } catch (error) { result = fail(a.length, error.message); }
    }
  }
  // Limit transformed PDB cache size when repeatedly changing references.
  if (alignmentCache.size >= 100) alignmentCache.delete(alignmentCache.keys().next().value);
  alignmentCache.set(key, result);
  return result;
}

function pct(n) { return (100*n).toFixed(1) + "%"; }
function modelLabel(model) {
  const id = model.key && !model.key.includes(":ID:")
    ? model.key.split(":").slice(1).join(":") : model.id.replace(/^RF\d{5}__/, "");
  return model.method + " " + model.number + " · " + id + " (" + model.length + " nt)";
}

async function loadStructureText(url) {
  const response = await fetch(url);
  if (!response.ok) throw new Error("HTTP " + response.status + " for " + url);
  const bytes = new Uint8Array(await response.arrayBuffer());
  if (bytes[0] === 0x1f && bytes[1] === 0x8b) {
    return pako.ungzip(bytes, { to: "string" });
  }
  return new TextDecoder().decode(bytes);
}

function plddtColor(atom) {
  const n = Number(atom.b);
  if (atom.b == null || !Number.isFinite(n) || n < 0 || n > 100) return "#AAAAAA";
  return n >= 90 ? "#0053D6" : n >= 70 ? "#65CBF3" : n >= 50 ? "#FFDB13" : "#FF7D45";
}

// All page state is scoped to one family.
function startViewer() {
  const $ = id => document.getElementById(id);
  const root = $("structure-explorer"), element = $("viewer");
  const mode = $("view-mode"), color = $("color-mode"), select = $("model-select");
  const pairSelect = $("pair-select"), refSelect = $("alignment-reference");
  const sidebar = $("representative-sidebar"), list = $("representative-list");
  const status = $("viewer-status");
  const methodButtons = [...root.querySelectorAll("[data-method]")];
  const repButtons = [...root.querySelectorAll("[data-representation]")];
  const urls = { AF3: element.dataset.pdbUrl, Nucleo: element.dataset.nucleoUrl, Mol1: element.dataset.mol1Url, Boltz2: element.dataset.boltz2Url, "OpenDDE v2": element.dataset.openddeV2Url };
  const availableMethods = METHOD_NAMES.filter(name => Boolean(urls[name]));
  const compareMethods = $("compare-methods");
  // Every nontrivial subset of available predictors, with all methods first.
  const comparisonSets = [];
  if (availableMethods.length >= 2) {
    comparisonSets.push(availableMethods);
    for (let size = 2; size < availableMethods.length; size++) {
      for (let mask = 1; mask < (1 << availableMethods.length); mask++) {
        const subset = availableMethods.filter((_, i) => mask & (1 << i));
        if (subset.length === size) comparisonSets.push(subset);
      }
    }
  }
  for (const names of comparisonSets) compareMethods.add(new Option(names.join(" + "), names.join("+")));
  const comparisonNames = () => compareMethods.value.split("+").filter(name => availableMethods.includes(name));
  const family = element.dataset.rfamId;
  const referenceId = normalizeId(element.dataset.referenceId).replace(/^RF\d{5}__/, "");
  const cache = new Map();
  let viewer, method = availableMethods[0] || "AF3", models = [], displayed = [], pairs = [], matching = {};
  let selected = new Set(), reference, current, currentPair;
  let styleName = "cartoon", busy = false, ready = false;
  // Metadata is optional: loading failure must not stop structure visualization.
  let metadata = null;
  let metadataSelection = [];
  if (element.dataset.metadataModule && $("rna-metadata") && $("family-metadata")) {
    import(element.dataset.metadataModule)
      .then(({createRfamMetadata}) => {
        metadata = createRfamMetadata({
          familyId: family,
          rnaContainer: $("rna-metadata"),
          familyContainer: $("family-metadata"),
          baseUrl: element.dataset.metadataBase || "/metadata/"
        });
        // A representative may already have loaded while the module was importing.
        return metadata.setSelection(metadataSelection);
      }).catch(error => {
        console.warn("Could not initialize Rfam metadata:", error);
        const rnaStatus = $("rna-metadata").querySelector("p");
        const familyStatus = $("family-metadata").querySelector("p");
        if (rnaStatus) rnaStatus.textContent = "RNA metadata is unavailable.";
        if (familyStatus) familyStatus.textContent = "Family metadata is unavailable.";
      });
  }
  const byId = uid => models.find(model => model.uid === uid);
  const option = (text, value) => new Option(text, value);
  const setText = (id, value) => { $(id).textContent = value; };
  const preferred = () => models.find(m => m.method === "AF3" &&
    normalizeId(m.id).replace(/^RF\d{5}__/, "") === referenceId) || models[0];

  async function getModels(name) {
    if (!cache.has(name)) {
      const data = await loadStructureText(urls[name]);
      const parsed = parseRepresentatives(data, name, family);
      if (!parsed.length) throw new Error("No coordinate models in " + name + " family PDB");
      cache.set(name, parsed);
    }
    return cache.get(name);
  }

  function clearDisplayed() {
    if (viewer) { viewer.removeAllModels(); viewer.render(); }
    displayed = [];
    updateInformation();
  }

  function updateControls() {
    const available = ready && !busy;
    methodButtons.forEach(b => {
      b.disabled = busy || (b.dataset.method === "Compare"
        ? availableMethods.length < 2 : !availableMethods.includes(b.dataset.method));
      b.setAttribute("aria-pressed", String(b.dataset.method === method));
    });
    for (const control of [mode, color, select, pairSelect, refSelect, $("auto-realign"),
      $("select-all-models"), $("deselect-all-models"), $("invert-model-selection"),
      $("realign-selected"), ...repButtons, $("reset-view")]) control.disabled = !available;
    const isCompare = method === "Compare";
    $("compare-method-controls").hidden = !isCompare || comparisonSets.length < 2;
    compareMethods.disabled = busy || comparisonSets.length < 2;
    const matchedOption = mode.querySelector('[value="matched"]');
    matchedOption.hidden = !isCompare || !pairs.length;
    matchedOption.disabled = !isCompare || !pairs.length;
    color.querySelector('[value="plddt"]').disabled = method !== "AF3";
    if (method !== "AF3" && color.value === "plddt") color.value = "method";
    $("single-model-controls").hidden = !available || mode.value !== "single";
    $("matched-controls").hidden = !available || mode.value !== "matched";
    sidebar.hidden = !available || !["selected","all"].includes(mode.value);
    $("method-legend").hidden = !available || color.value !== "method";
    for (const item of root.querySelectorAll("[data-legend-method]")) {
      item.hidden = !models.some(m => m.method === item.dataset.legendMethod);
    }
    $("confidence-legend").hidden = !available || color.value !== "plddt";
    const index = models.findIndex(m => m.uid === current);
    $("previous-model").disabled = !available || index <= 0;
    $("next-model").disabled = !available || index < 0 || index >= models.length - 1;
    $("download-representative").disabled = !available || displayed.length !== 1;
    $("pair-downloads").hidden = !available || mode.value !== "matched" || !currentPair;
    for (const name of METHOD_NAMES) {
      const button = $("download-pair-" + methodSlug(name));
      button.hidden = !currentPair?.members.some(m => m.method === name);
    }
    for (const button of repButtons) button.setAttribute("aria-pressed",
      String(button.dataset.representation === styleName));
  }

  function updateInformation() {
    const shown = displayed.map(d => d.model);
    metadataSelection = shown.map(model => ({
      id: model.id, method: model.method, length: model.length
    }));
    if (metadata) void metadata.setSelection(metadataSelection);
    updateControls();
  }

  function colorFor(model) {
    if (color.value === "method") return METHOD_COLORS[model.method];
    if (color.value === "model") return MODEL_COLORS[(model.number - 1 + (method === "Compare" ? 4 * METHOD_NAMES.indexOf(model.method) : 0)) % MODEL_COLORS.length];
    return null;
  }

  function applyStyle() {
    if (!viewer) return;
    for (const {model, handle} of displayed) {
      const spec = styleName === "stick" ? { radius: 0.18 }
        : styleName === "sphere" ? { scale: 0.25 } : {};
      const uniform = colorFor(model);
      if (uniform) spec.color = uniform;
      else if (color.value === "plddt" && model.method === "AF3") spec.colorfunc = plddtColor;
      else if (color.value === "spectrum") spec.color = "spectrum";
      handle.setStyle({}, { [styleName]: spec });
    }
    for (const swatch of list.querySelectorAll("[data-swatch]")) {
      const model = byId(swatch.dataset.swatch);
      swatch.style.backgroundColor = colorFor(model) || "#94a3b8";
    }
    updateControls();
    viewer.render();
  }

  function fitCamera() {
    viewer.resize();
    if (displayed.length) viewer.zoomTo();
    viewer.render();
  }

  function download(model) {
    if (!model) return;
    const blob = new Blob([model.pdb], {type:"chemical/x-pdb"});
    const url = URL.createObjectURL(blob);
    const link = document.createElement("a");
    link.href = url;
    link.download = family + "_" + model.method + "_representative_" + model.number + ".pdb";
    document.body.appendChild(link);
    link.click(); link.remove();
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }

  function populate() {
    select.replaceChildren(); refSelect.replaceChildren(); pairSelect.replaceChildren();
    for (const model of models) {
      const o = option(modelLabel(model), model.uid);
      o.title = model.id; select.add(o);
      refSelect.add(option(modelLabel(model), model.uid));
    }
    for (const [i,pair] of pairs.entries()) {
      pairSelect.add(option(modelLabel(pair.reference).replace(/^\S+ \d+ · /, ""), String(i)));
    }
    current = preferred()?.uid;
    reference = current;
    select.value = current; refSelect.value = reference;
    selected = new Set(models.map(m => m.uid));
    buildSidebar();
  }

  function buildSidebar() {
    list.replaceChildren();
    let last = "";
    for (const model of models) {
      if (last !== model.method) {
        const heading = document.createElement("h4");
        heading.textContent = model.method === "AF3" ? "AlphaFold 3" : model.method;
        heading.className = "sidebar-method-heading";
        list.append(heading); last = model.method;
      }
      const row = document.createElement("div");
      row.className = "representative-row"; row.title = model.id;
      const checkbox = document.createElement("input");
      checkbox.type = "checkbox"; checkbox.id = "check-" + model.uid.replace(":", "-");
      checkbox.dataset.uid = model.uid; checkbox.checked = selected.has(model.uid);
      checkbox.addEventListener("change", () => {
        if (checkbox.checked) selected.add(model.uid); else selected.delete(model.uid);
        selectionChanged();
      });
      const swatch = document.createElement("span");
      swatch.className = "representative-color"; swatch.dataset.swatch = model.uid;
      swatch.style.backgroundColor = colorFor(model) || "#94a3b8";
      const label = document.createElement("label");
      label.className = "representative-details"; label.htmlFor = checkbox.id;
      const title = document.createElement("strong");
      title.textContent = model.method + " " + model.number;
      const detail = document.createElement("small");
      detail.className = "sidebar-source";
      detail.textContent = (model.key && !model.key.includes(":ID:") ? model.key.split(":").slice(1).join(":") : model.id) + " · " + model.length + " nt";

      const rmsd = document.createElement("small");
      rmsd.className = "representative-rmsd"; rmsd.dataset.rmsd = model.uid;
      rmsd.textContent = "RMSD: —";
      const button = document.createElement("button");
      button.type = "button"; button.className = "sidebar-download";
      button.textContent = "↓"; button.title = "Download original " + title.textContent;
      button.setAttribute("aria-label", button.title);
      button.addEventListener("click", () => download(model));
      label.append(title, detail, rmsd);
      row.append(checkbox, swatch, label, button); list.append(row);
    }
    syncSelection();
  }

  function syncSelection() {
    list.querySelectorAll("[data-uid]").forEach(box => { box.checked = selected.has(box.dataset.uid); });
    setText("sidebar-count", selected.size + " of " + models.length + " selected");
  }

  function updateRmsds(pending = false) {
    for (const el of list.querySelectorAll("[data-rmsd]")) {
      const m = byId(el.dataset.rmsd), t = byId(reference);
      el.className = "representative-rmsd";
      el.title = "";
      if (pending) { el.textContent = "Pending realignment"; continue; }
      if (!t) { el.textContent = "RMSD: —"; continue; }
      if (m.uid === t.uid) { el.textContent = "Reference"; el.classList.add("rmsd-reference"); continue; }
      const fit = alignmentCache.get(m.uid + "->" + t.uid);
      if (!fit) { el.textContent = "RMSD: —"; continue; }
      if (!fit.aligned) { el.textContent = "Not aligned"; el.title = fit.reason; continue; }
      el.textContent = fit.rmsd.toFixed(2) + " Å · " + fit.matched + " C4′ (" + pct(fit.mobileCoverage) + ")";
      el.title = "Reference coverage " + pct(fit.targetCoverage);
    }
  }

  function renderModels(chosen, target = null) {
    viewer.removeAllModels(); displayed = [];
    let failures = 0;
    for (const model of chosen) {
      let fit = null, pdb = model.pdb;
      if (target && model.uid !== target.uid) {
        fit = fitRepresentative(model, target);
        if (!fit.aligned) { failures++; continue; }
        pdb = fit.pdb;
      }
      try {
        displayed.push({ model, fit, handle: viewer.addModel(pdb, "pdb") });
      } catch (error) { console.error(error); failures++; }
    }
    applyStyle(); updateInformation(); fitCamera();
    const fitList = displayed.filter(d => d.fit).map(d => d.fit.rmsd);
    status.textContent = target
      ? "Displayed " + displayed.length + " of " + chosen.length + " selected · Reference: " + target.method + " " + target.number
        + (fitList.length ? " · Mean C4′ RMSD: " + (fitList.reduce((a,b)=>a+b,0)/fitList.length).toFixed(2) + " Å" : "")
        + (failures ? " · " + failures + " could not be aligned/rendered" : "")
      : "Displaying " + displayed.length + " of " + models.length + " representatives"
        + (failures ? " · " + failures + " could not be rendered" : "");
    return failures;
  }

  function showSingle(uid) {
    const model = byId(uid);
    if (!model) return;
    current = uid; select.value = uid; currentPair = null;
    $("pair-statistics").hidden = true;
    renderModels([model]);
    updateControls();
  }

  function showPair(index) {
    const pair = pairs[index];
    if (!pair) return;
    const target = pair.reference;
    currentPair = pair; current = target.uid; select.value = current;
    selected = new Set(pair.members.map(m => m.uid)); reference = target.uid;
    refSelect.value = reference; syncSelection();
    const failureCount = renderModels(pair.members, target);
    $("pair-statistics").hidden = false;
    setText("pair-reference", target.method + " " + target.number);
    const rows = $("pair-fit-rows");
    rows.replaceChildren();
    for (const model of pair.members) {
      if (model.uid === target.uid) continue;
      const fit = alignmentCache.get(model.uid + "->" + target.uid);
      const row = document.createElement("tr");
      const values = [model.method + " " + model.number,
        fit?.aligned ? fit.rmsd.toFixed(2) + " Å" : "Unavailable",
        fit?.aligned ? fit.matched + " / " + target.length : "—",
        fit?.aligned ? pct(fit.targetCoverage) + " / " + pct(fit.mobileCoverage) : "—"];
      for (const value of values) {
        const cell = document.createElement("td");
        cell.textContent = value; row.append(cell);
      }
      rows.append(row);
    }
    if (!failureCount) status.textContent = "Superimposed " + pair.members.map(m=>m.method).join(" + ")
      + " · identical modeled sequence · " + target.length + " nt";
    updateControls();
  }

  function realignSelected() {
    if (!ready || busy) return;
    const chosen = models.filter(m => selected.has(m.uid));
    if (chosen.length > 50 && !window.confirm("Display " + chosen.length + " models? This may slow your browser.")) {
      status.textContent = "Selection pending; fewer representatives may be faster.";
      updateRmsds(true); return;
    }
    $("pair-statistics").hidden = true; currentPair = null;
    if (!chosen.length) {
      clearDisplayed(); status.textContent = "No representatives selected."; updateRmsds(); return;
    }
    renderModels(chosen, byId(reference) || chosen[0]);
    updateRmsds();
  }

  function selectionChanged() {
    if (mode.value === "all" && selected.size !== models.length) mode.value = "selected";
    syncSelection();
    if ($("auto-realign").checked) realignSelected();
    else { updateRmsds(true); status.textContent = "Selection pending — click Realign selected models."; }
  }

  function changeViewMode() {
    if (!ready || busy) return;
    currentPair = null; $("pair-statistics").hidden = true;
    if (mode.value === "single") {
      updateControls(); showSingle(current || preferred().uid);
    } else if (mode.value === "matched" && pairs.length) {
      color.value = "method"; styleName = "cartoon";
      updateControls(); showPair(Number(pairSelect.value || 0));
    } else {
      if (mode.value === "matched") mode.value = "selected";
      if (mode.value === "all") selected = new Set(models.map(m => m.uid));
      color.value = method === "Compare" ? "method" : "model";
      styleName = "cartoon";
      syncSelection(); updateControls(); realignSelected();
    }
    requestAnimationFrame(fitCamera);
  }

  async function switchMethod(next) {
    if (busy || (next === "Compare" ? availableMethods.length < 2 : !availableMethods.includes(next))) return;
    const previousModel = byId(current);
    busy = true; ready = false; method = next;
    currentPair = null; models = []; pairs = []; current = null;
    clearDisplayed(); $("pair-statistics").hidden = true;
    $("pair-summary").hidden = true; $("retry-load").hidden = true;
    updateControls();
    setText("family-model-count", "Loading " + (next === "Compare" ? "selected prediction methods" : next) + "…");
    status.textContent = "Downloading and processing " + (next === "Compare" ? "selected family files" : next + " family file") + "…";
    try {
      if (!viewer) viewer = $3Dmol.createViewer(element, { backgroundColor:"white" });
      const names = next === "Compare" ? comparisonNames() : [next];
      models = (await Promise.all(names.map(getModels))).flat();
      matching = matchPairs(models, names); pairs = matching.pairs;
      populate();
      // Retain the same representative across method switches when its identity
      // and modeled sequence are unambiguous. Never pair by model number.
      if (previousModel?.key) {
        const same = models.filter(m => m.key === previousModel.key && identicalRNA(m, previousModel));
        if (next !== "Compare" && same.length === 1) {
          current = reference = same[0].uid; select.value = current; refSelect.value = reference;
        }
      }
      if (next === "Compare") {
        const pairIndex = pairs.findIndex(p => p.key === previousModel?.key &&
          identicalRNA(p.reference, previousModel));
        const firstPair = pairs[Math.max(0, pairIndex)];
        if (firstPair) pairSelect.value = String(Math.max(0, pairIndex));
        selected = firstPair ? new Set(firstPair.members.map(m => m.uid))
          : new Set(names.map(name => models.find(m => m.method === name)?.uid).filter(Boolean));
        syncSelection();
      }
      mode.value = next === "Compare" ? (pairs.length ? "matched" : "selected") : "single";
      color.value = next === "Compare" ? "method" : "element";
      if (next === "Compare") {
        setText("family-model-count", names.map(name => models.filter(m=>m.method===name).length + " " + name).join(" · ") + " representatives");
        $("pair-summary").hidden = false;
        $("pair-summary").textContent = pairs.length + " verified matched-sequence groups · "
          + matching.mismatched + " differing/unsupported sequences · " + matching.ambiguous + " ambiguous IDs."
          + (!pairs.length ? " Select representatives for sequence-guided ensemble alignment instead." : "");
      } else {
        setText("family-model-count", models.length + " " + next + " structural representatives");
      }
      ready = true; busy = false;
      changeViewMode();
    } catch (error) {
      console.error(error);
      busy = false; ready = false; clearDisplayed();
      status.textContent = "Could not load " + next + ": " + error.message;
      setText("family-model-count", next + " models unavailable");
      $("retry-load").hidden = false; updateControls();
    }
  }

  methodButtons.forEach(b => b.addEventListener("click", () => {
    if (!ready || b.dataset.method !== method) switchMethod(b.dataset.method);
  }));
  compareMethods.addEventListener("change", () => { if (method === "Compare") switchMethod("Compare"); });
  $("retry-load").addEventListener("click", () => switchMethod(method));
  mode.addEventListener("change", changeViewMode);
  color.addEventListener("change", applyStyle);
  select.addEventListener("change", () => showSingle(select.value));
  pairSelect.addEventListener("change", () => showPair(Number(pairSelect.value)));
  $("previous-model").addEventListener("click", () => showSingle(models[models.findIndex(m=>m.uid===current)-1]?.uid));
  $("next-model").addEventListener("click", () => showSingle(models[models.findIndex(m=>m.uid===current)+1]?.uid));
  repButtons.forEach(b => b.addEventListener("click", () => { styleName=b.dataset.representation; applyStyle(); }));
  $("reset-view").addEventListener("click", fitCamera);
  $("download-representative").addEventListener("click", () => { if (displayed.length===1) download(displayed[0].model); });
  for (const name of METHOD_NAMES) $("download-pair-" + methodSlug(name)).addEventListener("click",
    () => download(currentPair?.members.find(m => m.method === name)));
  $("select-all-models").addEventListener("click", () => { selected=new Set(models.map(m=>m.uid)); selectionChanged(); });
  $("deselect-all-models").addEventListener("click", () => { selected.clear(); selectionChanged(); });
  $("invert-model-selection").addEventListener("click", () => {
    selected=new Set(models.filter(m=>!selected.has(m.uid)).map(m=>m.uid)); selectionChanged();
  });
  refSelect.addEventListener("change", () => { reference=refSelect.value; selectionChanged(); });
  $("realign-selected").addEventListener("click", realignSelected);
  $("auto-realign").addEventListener("change", () => { if ($("auto-realign").checked) realignSelected(); });
  window.addEventListener("resize", () => { if(viewer) { viewer.resize(); viewer.render(); } });
  if (availableMethods.length) switchMethod(availableMethods[0]);
  else { status.textContent = "No prediction archives available for this family."; updateControls(); }
}

// Expose pure data and alignment routines only in Node, for regression tests.
if (typeof module !== "undefined" && module.exports) {
  module.exports = { normalizeId, sourceKey, extractRNA, parseRepresentatives, identicalRNA,
    matchPairs, calculateRotation, calculateRMSD, transformCoordinate, transformPDB, fitRepresentative };
} else {
  startViewer();
}
