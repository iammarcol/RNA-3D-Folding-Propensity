console.log("NEW MULTI-REPRESENTATIVE VIEWER LOADED");
let viewer = null;
let representatives = [];
let displayedModels = [];
let currentIndex = 0;
let currentStyle = "cartoon";

const viewerElement = document.getElementById("viewer");
const pdbUrl = viewerElement.dataset.pdbUrl;
const rfamId = viewerElement.dataset.rfamId;
const referenceId = viewerElement.dataset.referenceId;

const modelSelect = document.getElementById("model-select");
const multipleSelect = document.getElementById(
  "multiple-model-select"
);

const viewMode = document.getElementById("view-mode");
const colorMode = document.getElementById("color-mode");
const statusElement = document.getElementById("viewer-status");

const modelColors = [
  "#4477AA",
  "#EE6677",
  "#228833",
  "#CCBB44",
  "#66CCEE",
  "#AA3377",
  "#EE7733",
  "#332288",
  "#44AA99",
  "#882255",
  "#999933",
  "#117733"
];

// ============================================================
// 1. Load compressed or uncompressed PDB
// ============================================================

async function loadStructureText(url) {

  const response = await fetch(url);

  if (!response.ok) {
    throw new Error(`Could not load PDB file: ${url}`);
  }

  const buffer = new Uint8Array(
    await response.arrayBuffer()
  );

  // Check gzip signature
  // Also supports servers that decompress gzip automatically

  if (buffer[0] === 0x1f && buffer[1] === 0x8b) {
    return pako.ungzip(buffer, { to: "string" });
  }

  return new TextDecoder().decode(buffer);
}

// ============================================================
// 2. Split family PDB into independent representatives
// ============================================================

function parseRepresentatives(pdbData) {

  const lines = pdbData.split(/\r?\n/);
  const models = [];

  let currentLines = [];
  let source = "";
  let pendingSource = "";
  let insideModel = false;

  function saveModel() {

    const hasAtoms = currentLines.some(line =>
      line.startsWith("ATOM  ") ||
      line.startsWith("HETATM")
    );

    if (!hasAtoms) {
      currentLines = [];
      return;
    }

    const index = models.length;

    const id = source || `Representative_${index + 1}`;

    models.push({
      index: index,
      id: id,
      pdb: currentLines.join("\n") + "\nEND\n",
      length: countRNAResidues(currentLines)
    });

    currentLines = [];
  }

  for (const line of lines) {

    const sourceMatch = line.match(
      /^REMARK\s+SOURCE:\s*(.+)$/
    );

    if (sourceMatch) {

      if (insideModel) {
        source = sourceMatch[1].trim();
      } else {
        pendingSource = sourceMatch[1].trim();
      }

      continue;
    }

    if (line.startsWith("MODEL ")) {

      if (currentLines.length > 0) {
        saveModel();
      }

      source = pendingSource;
      pendingSource = "";
      insideModel = true;
      continue;
    }

    if (line.startsWith("ENDMDL")) {

      saveModel();

      insideModel = false;
      source = "";

      continue;
    }

    if (
      line.startsWith("ATOM  ") ||
      line.startsWith("HETATM") ||
      line.startsWith("TER") ||
      line.startsWith("ANISOU")
    ) {

      if (!source && pendingSource) {
        source = pendingSource;
        pendingSource = "";
      }

      currentLines.push(line);
    }
  }

  // Also supports ordinary single-model PDB files

  if (currentLines.length > 0) {
    saveModel();
  }

  return models;
}

// ============================================================
// 3. Count RNA residues
// ============================================================

function countRNAResidues(lines) {

  const residues = new Set();

  const rnaNames = new Set([
    "A", "U", "G", "C", "N"
  ]);

  for (const line of lines) {

    if (!line.startsWith("ATOM  ")) {
      continue;
    }

    const residueName = line.slice(17, 20).trim();

    if (!rnaNames.has(residueName)) {
      continue;
    }

    const chain = line.slice(21, 22);
    const residueNumber = line.slice(22, 26).trim();
    const insertionCode = line.slice(26, 27);

    residues.add(
      `${chain}:${residueNumber}:${insertionCode}`
    );
  }

  return residues.size;
}

// ============================================================
// 4. Populate representative selectors
// ============================================================

function populateSelectors() {

  modelSelect.replaceChildren();
  multipleSelect.replaceChildren();

  representatives.forEach((model, index) => {

    const label =
      `${index + 1}. ${model.id} (${model.length} nt)`;

    const option = new Option(label, index);

    option.title = model.id;

    modelSelect.add(option);

    multipleSelect.add(
      new Option(label, index)
    );
  });

  document.getElementById(
    "family-model-count"
  ).textContent =
    `${representatives.length.toLocaleString()} ` +
    `structural representatives`;

  // Prefer the original reference model when identifiable

  const referenceIndex = representatives.findIndex(
    model =>
      model.id === referenceId ||
      model.id.replace(/^RF\d{5}__/, "") === referenceId
  );

  currentIndex = referenceIndex >= 0
    ? referenceIndex
    : 0;

  modelSelect.value = String(currentIndex);

  multipleSelect.options[currentIndex].selected = true;
}


// ============================================================
// Automatic RNA structural superposition
// ============================================================

const alignmentCache = new Map();

function extractRNA(pdb) {

  const residues = new Map();

  for (const line of pdb.split(/\r?\n/)) {

    if (!line.startsWith("ATOM  ")) continue;

    const base = line.slice(17, 20).trim();

    if (!["A", "U", "G", "C", "N"].includes(base)) {
      continue;
    }

    const key = line.slice(21, 27);
    const atom = line.slice(12, 16).trim();

    if (!residues.has(key)) {
      residues.set(key, {
        base: base,
        coord: null
      });
    }

    if (atom === "C4'" || atom === "C4*") {

      const coord = [
        parseFloat(line.slice(30, 38)),
        parseFloat(line.slice(38, 46)),
        parseFloat(line.slice(46, 54))
      ];

      if (coord.every(Number.isFinite)) {
        residues.get(key).coord = coord;
      }
    }
  }

  return Array.from(residues.values());
}


// ============================================================
// Needleman-Wunsch sequence alignment
// ============================================================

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

  // Shift the matrix so power iteration finds
  // the largest algebraic eigenvalue.

  const shift = Math.max(
    ...N.map(row =>
      row.reduce((sum, x) => sum + Math.abs(x), 0)
    )
  );

  for (let i = 0; i < 4; i++) {
    N[i][i] += shift;
  }

  // Try four starting vectors to avoid
  // missing the optimal eigenvector.

  let bestQ = [1, 0, 0, 0];
  let bestValue = -Infinity;

  for (let start = 0; start < 4; start++) {

    let q = [0, 0, 0, 0];
    q[start] = 1;

    for (let iteration = 0; iteration < 300; iteration++) {

      const next = N.map(row =>
        row.reduce(
          (sum, value, i) => sum + value * q[i],
          0
        )
      );

      const norm = Math.hypot(...next);

      if (norm < 1e-12) break;

      q = next.map(x => x / norm);
    }

    const value = q.reduce(
      (sum, x, i) =>
        sum + x * N[i].reduce(
          (s, y, j) => s + y * q[j],
          0
        ),
      0
    );

    if (value > bestValue) {
      bestValue = value;
      bestQ = q;
    }
  }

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
      return line;
    }

    const transformed = transformCoordinate(
      coord,
      fit
    );

    const xyz = transformed.map(
      x => x.toFixed(3).padStart(8, " ")
    ).join("");

    return (
      line.slice(0, 30) +
      xyz +
      line.slice(54)
    );

  }).join("\n");
}


// ============================================================
// Align one representative to the reference
// ============================================================

function superimposeRepresentative(
  mobileIndex,
  referenceIndex
) {

  const key = `${mobileIndex}:${referenceIndex}`;

  if (alignmentCache.has(key)) {
    return alignmentCache.get(key);
  }

  const mobile = representatives[mobileIndex];
  const reference = representatives[referenceIndex];

  if (mobileIndex === referenceIndex) {

    return {
      pdb: mobile.pdb,
      rmsd: 0,
      aligned: true,
      matched: extractRNA(mobile.pdb)
        .filter(r => r.coord).length
    };
  }

  const mobileRNA = extractRNA(mobile.pdb);
  const referenceRNA = extractRNA(reference.pdb);

  const pairs = alignSequences(
    mobileRNA,
    referenceRNA
  );

  const mobileCoords = [];
  const referenceCoords = [];

  for (const [i, j] of pairs) {

    if (
      mobileRNA[i].coord &&
      referenceRNA[j].coord
    ) {

      mobileCoords.push(mobileRNA[i].coord);
      referenceCoords.push(referenceRNA[j].coord);
    }
  }

  if (mobileCoords.length < 3) {

    console.warn(
      `Insufficient matching atoms for ${mobile.id}`
    );

    return {
      pdb: mobile.pdb,
      rmsd: null,
      aligned: false,
      matched: mobileCoords.length
    };
  }

  const fit = calculateRotation(
    mobileCoords,
    referenceCoords
  );

  const rmsd = calculateRMSD(
    mobileCoords,
    referenceCoords,
    fit
  );

  const result = {
    pdb: transformPDB(mobile.pdb, fit),
    rmsd: rmsd,
    aligned: true,
    matched: mobileCoords.length
  };

  alignmentCache.set(key, result);

  console.log(
    `${mobile.id}: RMSD = ${rmsd.toFixed(2)} Å, ` +
    `${mobileCoords.length} matched residues`
  );

  return result;
}

// ============================================================
// 5. Display one or more representatives
// ============================================================

function displayModels(indices) {

  if (!viewer || indices.length === 0) {
    return;
  }

  viewer.removeAllModels();
  displayedModels = [];

  const superimpose =
    viewMode.value !== "single";

  // Use the original reference model if identifiable.

  let referenceIndex = sidebarReferenceIndex;

  if (
    referenceIndex < 0 ||
    referenceIndex >= representatives.length
  ) {
    referenceIndex = indices[0];
  }

  // Otherwise use the first selected representative.

  if (referenceIndex < 0) {
    referenceIndex = indices[0];
  }

  let alignedCount = 0;
  let failedCount = 0;

  const rmsdValues = [];

  for (const index of indices) {

    const representative = representatives[index];

    if (!representative) continue;

    let pdbData = representative.pdb;
    let alignment = null;

    if (superimpose) {

      alignment = superimposeRepresentative(
        index,
        referenceIndex
      );

      if (!alignment.aligned) {

        failedCount++;
        continue;
      }

      pdbData = alignment.pdb;

      alignedCount++;

      if (index !== referenceIndex) {
        rmsdValues.push(alignment.rmsd);
      }
    }

    const model = viewer.addModel(
      pdbData,
      "pdb"
    );

    displayedModels.push({
      index: index,
      model: model,
      alignment: alignment
    });
  }

  applyStyle();

  viewer.zoomTo();
  viewer.render();
  viewer.resize();

  if (displayedModels.length === 0) {

    statusElement.textContent =
      "No representatives could be aligned.";

    return;
  }

  updateDisplayedInformation(
    displayedModels.map(item => item.index)
  );

  if (superimpose) {

    const meanRMSD = rmsdValues.length
      ? rmsdValues.reduce((a, b) => a + b, 0)
        / rmsdValues.length
      : 0;

    statusElement.textContent =
      `Superimposed ${alignedCount} of ` +
      `${indices.length} selected representatives` +
      ` | Reference: ${referenceIndex + 1}` +
      (rmsdValues.length
        ? ` | Mean C4′ RMSD: ${meanRMSD.toFixed(2)} Å`
        : "") +
      (failedCount
        ? ` | ${failedCount} alignment failures`
        : "");

  } else {

    statusElement.textContent =
      `Displaying 1 of ` +
      `${representatives.length} representatives`;
  }
}

// ============================================================
// 6. Update representative metadata
// ============================================================

function updateDisplayedInformation(indices) {

  const numberElement = document.getElementById(
    "current-model-number"
  );

  const idElement = document.getElementById(
    "current-model-id"
  );

  const lengthElement = document.getElementById(
    "current-model-length"
  );

  const downloadButton = document.getElementById(
    "download-representative"
  );

  if (indices.length === 1) {

    const index = indices[0];
    const model = representatives[index];

    currentIndex = index;

    modelSelect.value = String(index);

    numberElement.textContent =
      `${index + 1} / ${representatives.length}`;

    idElement.textContent = model.id;

    lengthElement.textContent =
      `${model.length} nt`;

    downloadButton.disabled = false;

  } else {

    const lengths = indices.map(
      index => representatives[index].length
    );

    numberElement.textContent =
      `${indices.length} representatives`;

    idElement.textContent =
      "Multiple structures displayed";

    const minLength = lengths.reduce(
      (a, b) => Math.min(a, b)
    );

    const maxLength = lengths.reduce(
      (a, b) => Math.max(a, b)
    );

    lengthElement.textContent =
      `${minLength}–${maxLength} nt`;

    downloadButton.disabled = true;
  }

  updateNavigation();
}

// ============================================================
// 7. Color by pLDDT
// ============================================================

function plddtColor(atom) {

  const confidence = Number(atom.b);

  if (
    atom.b == null ||
    !Number.isFinite(confidence) ||
    confidence < 0 ||
    confidence > 100
  ) {
    return "#AAAAAA";
  }

  if (confidence >= 90) return "#0053D6";
  if (confidence >= 70) return "#65CBF3";
  if (confidence >= 50) return "#FFDB13";

  return "#FF7D45";
}

// ============================================================
// 8. Representation and coloring
// ============================================================

function applyStyle() {

  if (!viewer) return;

  const coloring = colorMode.value;

  for (const item of displayedModels) {

    let style = {};

    if (currentStyle === "stick") {
      style = {
        stick: { radius: 0.18 }
      };
    }

    if (currentStyle === "sphere") {
      style = {
        sphere: { scale: 0.25 }
      };
    }

    if (currentStyle === "line") {
      style = {
        line: {}
      };
    }

    if (currentStyle === "cartoon") {
      style = {
        cartoon: {}
      };
    }

    for (const representation of Object.values(style)) {

      if (coloring === "model") {

        representation.color =
          modelColors[item.index % modelColors.length];

      } else if (coloring === "plddt") {

        representation.colorfunc = plddtColor;

      } else if (coloring === "spectrum") {

        representation.color = "spectrum";
      }
    }

    item.model.setStyle({}, style);
  }

  document.getElementById(
    "confidence-legend"
  ).hidden = coloring !== "plddt";

  viewer.render();
}

function setStick() {
  currentStyle = "stick";
  applyStyle();
}

function setSphere() {
  currentStyle = "sphere";
  applyStyle();
}

function setLine() {
  currentStyle = "line";
  applyStyle();
}

function setCartoon() {
  currentStyle = "cartoon";
  applyStyle();
}

function resetView() {

  if (!viewer) return;

  viewer.zoomTo();
  viewer.render();
}

// ============================================================
// 9. Representative navigation
// ============================================================

function updateNavigation() {

  document.getElementById(
    "previous-model"
  ).disabled = currentIndex <= 0;

  document.getElementById(
    "next-model"
  ).disabled =
    currentIndex >= representatives.length - 1;
}

function showSingleModel(index) {

  if (
    index < 0 ||
    index >= representatives.length
  ) {
    return;
  }

  currentIndex = index;

  displayModels([index]);
}

function changeViewMode() {

  const mode = viewMode.value;

  document.getElementById(
    "single-model-controls"
  ).hidden = mode !== "single";

  // The sidebar replaces the old multiple selector.

  document.getElementById(
    "multiple-model-controls"
  ).hidden = true;

  sidebar.hidden = mode === "single";

  if (mode === "single") {

    showSingleModel(currentIndex);

  } else if (mode === "selected") {

    currentStyle = "cartoon";

    synchronizeSidebar();

    realignSelectedModels();

  } else if (mode === "all") {

    if (representatives.length > 50) {

      const proceed = window.confirm(
        `This family contains ${representatives.length} ` +
        `structures. Displaying all of them may slow ` +
        `down your browser. Continue?`
      );

      if (!proceed) {

        viewMode.value = "single";
        changeViewMode();
        return;
      }
    }

    selectedRepresentatives = new Set(
      representatives.map((_, i) => i)
    );

    currentStyle = "cartoon";

    synchronizeSidebar();

    realignSelectedModels();
  }

  requestAnimationFrame(() => {

    viewer.resize();
    viewer.zoomTo();
    viewer.render();
  });
}

function showSelectedModels() {

  const indices = Array.from(
    multipleSelect.selectedOptions
  ).map(option => Number(option.value));

  if (indices.length === 0) {

    statusElement.textContent =
      "Select at least one representative.";

    return;
  }

  colorMode.value = "model";
  currentStyle = "cartoon";

  displayModels(indices);
}

// ============================================================
// 10. Download individual representative
// ============================================================

function downloadRepresentative() {

  if (displayedModels.length !== 1) {
    return;
  }

  const index = displayedModels[0].index;
  const representative = representatives[index];

  const blob = new Blob(
    [representative.pdb],
    { type: "chemical/x-pdb" }
  );

  const url = URL.createObjectURL(blob);

  const link = document.createElement("a");

  link.href = url;

  link.download =
    `${rfamId}_representative_${index + 1}.pdb`;

  document.body.appendChild(link);
  link.click();
  link.remove();

  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

// ============================================================
// 11. Initialize viewer
// ============================================================

async function initializeViewer() {

  try {

    viewer = $3Dmol.createViewer(viewerElement, {
      backgroundColor: "white"
    });

    statusElement.textContent =
      "Downloading family structures...";

    const pdbData = await loadStructureText(pdbUrl);

    statusElement.textContent =
      "Processing representatives...";

    representatives = parseRepresentatives(pdbData);

    if (representatives.length === 0) {
      throw new Error("No valid PDB models found.");
    }

    console.log(
      `Loaded ${representatives.length} representatives`
    );

    populateSelectors();

    initializeSidebar();

    showSingleModel(currentIndex);

    setTimeout(() => {
      viewer.resize();
      viewer.zoomTo();
      viewer.render();
    }, 300);

  } catch (error) {

    console.error(error);

    statusElement.textContent =
      `Could not load structures: ${error.message}`;
  }
}

// ============================================================
// 12. Event listeners
// ============================================================

modelSelect.addEventListener("change", () => {

  showSingleModel(Number(modelSelect.value));
});

viewMode.addEventListener(
  "change",
  changeViewMode
);

colorMode.addEventListener(
  "change",
  applyStyle
);

document.getElementById(
  "previous-model"
).addEventListener("click", () => {

  showSingleModel(currentIndex - 1);
});

document.getElementById(
  "next-model"
).addEventListener("click", () => {

  showSingleModel(currentIndex + 1);
});

document.getElementById(
  "show-selected"
).addEventListener(
  "click",
  showSelectedModels
);

document.getElementById(
  "download-representative"
).addEventListener(
  "click",
  downloadRepresentative
);

window.addEventListener("resize", () => {

  if (viewer) {
    viewer.resize();
    viewer.render();
  }
});

// ============================================================
// Interactive representative sidebar
// ============================================================

let selectedRepresentatives = new Set();
let sidebarReferenceIndex = 0;

const sidebar = document.getElementById(
  "representative-sidebar"
);

const representativeList = document.getElementById(
  "representative-list"
);

const alignmentReference = document.getElementById(
  "alignment-reference"
);

const autoRealign = document.getElementById(
  "auto-realign"
);

function initializeSidebar() {

  representativeList.replaceChildren();
  alignmentReference.replaceChildren();

  selectedRepresentatives = new Set(
    representatives.map((_, i) => i)
  );

  const originalReference = representatives.findIndex(
    model =>
      model.id === referenceId ||
      model.id.replace(/^RF\d{5}__/, "") === referenceId
  );

  sidebarReferenceIndex =
    originalReference >= 0 ? originalReference : 0;

  representatives.forEach((model, index) => {

    const option = new Option(
      `Model ${index + 1} (${model.length} nt)`,
      index
    );

    alignmentReference.add(option);

    const row = document.createElement("div");
    row.className = "representative-row";
    row.title = model.id;

    const checkbox = document.createElement("input");

    checkbox.type = "checkbox";
    checkbox.checked = true;
    checkbox.dataset.index = index;
    checkbox.id = `representative-check-${index}`;

    checkbox.addEventListener("change", () => {

      if (checkbox.checked) {
        selectedRepresentatives.add(index);
      } else {
        selectedRepresentatives.delete(index);
      }

      updateSidebarCount();

      if (autoRealign.checked) {
        realignSelectedModels();
      }
    });

    const swatch = document.createElement("span");

    swatch.className = "representative-color";

    swatch.style.backgroundColor =
      modelColors[index % modelColors.length];

    const information = document.createElement("label");

    information.htmlFor = checkbox.id;
    information.className = "representative-details";

    const name = document.createElement("strong");

    name.textContent = `Model ${index + 1}`;

    const length = document.createElement("small");

    length.textContent = `${model.length} nt`;

    const rmsd = document.createElement("small");

    rmsd.id = `model-rmsd-${index}`;
    rmsd.className = "representative-rmsd";
    rmsd.textContent = "RMSD: —";

    information.append(name, length, rmsd);

    row.append(checkbox, swatch, information);

    representativeList.appendChild(row);
  });

  alignmentReference.value =
    String(sidebarReferenceIndex);

  updateSidebarCount();
}


// ============================================================
// Update selected representative count
// ============================================================

function updateSidebarCount() {

  document.getElementById(
    "sidebar-count"
  ).textContent =
    `${selectedRepresentatives.size} of ` +
    `${representatives.length} selected`;
}


// ============================================================
// Synchronize checkboxes
// ============================================================

function synchronizeSidebar() {

  representativeList.querySelectorAll(
    'input[type="checkbox"]'
  ).forEach(checkbox => {

    checkbox.checked =
      selectedRepresentatives.has(
        Number(checkbox.dataset.index)
      );
  });

  updateSidebarCount();
}


// ============================================================
// Update RMSD values
// ============================================================

function updateSidebarRMSD() {

  for (let i = 0; i < representatives.length; i++) {

    const element = document.getElementById(
      `model-rmsd-${i}`
    );

    if (!element) continue;

    element.className = "representative-rmsd";

    if (i === sidebarReferenceIndex) {

      element.textContent = "Reference";
      element.classList.add("rmsd-reference");

      continue;
    }

    const displayed = displayedModels.find(
      item => item.index === i
    );

    const cached = alignmentCache.get(
      `${i}:${sidebarReferenceIndex}`
    );

    const result = displayed?.alignment || cached;

    if (!result || !result.aligned) {

      element.textContent = "RMSD: —";
      continue;
    }

    element.textContent =
      `RMSD: ${result.rmsd.toFixed(2)} Å`;

    element.title =
      `${result.matched} corresponding C4′ atoms`;

    if (result.rmsd < 2) {

      element.classList.add("rmsd-good");

    } else if (result.rmsd < 5) {

      element.classList.add("rmsd-medium");

    } else {

      element.classList.add("rmsd-poor");
    }
  }
}


// ============================================================
// Realign selected representatives
// ============================================================

function realignSelectedModels() {

  const indices = Array.from(
    selectedRepresentatives
  ).sort((a, b) => a - b);

  if (indices.length === 0) {

    viewer.removeAllModels();
    displayedModels = [];
    viewer.render();

    statusElement.textContent =
      "No representatives selected.";

    document.getElementById(
      "current-model-number"
    ).textContent = "—";

    document.getElementById(
      "current-model-id"
    ).textContent = "—";

    document.getElementById(
      "current-model-length"
    ).textContent = "—";

    document.getElementById(
      "download-representative"
    ).disabled = true;

    return;
  }

  colorMode.value = "model";

  displayModels(indices);

  updateSidebarRMSD();
}


// ============================================================
// Sidebar buttons
// ============================================================

document.getElementById(
  "select-all-models"
).addEventListener("click", () => {

  selectedRepresentatives = new Set(
    representatives.map((_, i) => i)
  );

  synchronizeSidebar();

  if (autoRealign.checked) {
    realignSelectedModels();
  }
});


document.getElementById(
  "deselect-all-models"
).addEventListener("click", () => {

  selectedRepresentatives.clear();

  synchronizeSidebar();

  if (autoRealign.checked) {
    realignSelectedModels();
  }
});


document.getElementById(
  "invert-model-selection"
).addEventListener("click", () => {

  selectedRepresentatives = new Set(
    representatives
      .map((_, i) => i)
      .filter(i => !selectedRepresentatives.has(i))
  );

  synchronizeSidebar();

  if (autoRealign.checked) {
    realignSelectedModels();
  }
});


alignmentReference.addEventListener("change", () => {

  sidebarReferenceIndex =
    Number(alignmentReference.value);

  if (autoRealign.checked) {
    realignSelectedModels();
  } else {

    representativeList.querySelectorAll(
      ".representative-rmsd"
    ).forEach(element => {
      element.textContent = "RMSD: pending";
      element.className = "representative-rmsd";
    });
  }
});


document.getElementById(
  "realign-selected"
).addEventListener(
  "click",
  realignSelectedModels
);


autoRealign.addEventListener("change", () => {

  if (autoRealign.checked) {
    realignSelectedModels();
  }
});

initializeViewer();