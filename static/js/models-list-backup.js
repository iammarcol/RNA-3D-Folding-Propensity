const modelGrid = document.getElementById("modelGrid");
const sortMetric = document.getElementById("sortMetric");
const sortDirection = document.getElementById("sortDirection");
const modelCount = document.getElementById("modelCount");
let models = [];

fetch("/data/models.json", { cache: "no-cache" })
  .then(response => {
    if (!response.ok) throw new Error("Could not load models.json");
    return response.json();
  })
  .then(data => {
    models = data;
    renderModels();
  })
  .catch(error => {
    console.error(error);
    const p = document.createElement("p");
    p.textContent = "Could not load model list.";
    modelGrid.replaceChildren(p);
  });

sortMetric.addEventListener("change", renderModels);
sortDirection.addEventListener("change", renderModels);

function renderModels() {
  const metric = sortMetric.value;
  const direction = sortDirection.value;
  const sortedModels = [...models].sort((a, b) => {
    const aValue = getSortableValue(a, metric);
    const bValue = getSortableValue(b, metric);
    // Put missing values at the bottom, regardless of sorting direction.
    if (aValue === null && bValue === null) return 0;
    if (aValue === null) return 1;
    if (bValue === null) return -1;
    const comparison = metric === "rfam_id"
      ? String(aValue).localeCompare(String(bValue))
      : Number(aValue) - Number(bValue);
    return direction === "asc" ? comparison : -comparison;
  });
  const cards = document.createDocumentFragment();
  modelCount.textContent = sortedModels.length.toLocaleString("en-US") + " Rfam families";
  sortedModels.forEach(model => {
    const card = document.createElement("a");
    card.className = "model-card";
    card.href = model.url;
    const title = document.createElement("h2");
    title.textContent = model.rfam_id;
    const meta = document.createElement("div");
    meta.className = "card-meta";
    addMetric(meta, "AF3 reference pTM", model.ptm);
    addMetric(meta, "AF3 reference TM-similarity", model.tm_similarity);
    addMetric(meta, "AF3 reference length", model.length, " nt");
    card.append(title, meta);
    cards.append(card);
  });
  modelGrid.replaceChildren(cards);
}

function getSortableValue(model, metric) {
  const value = model[metric];
  if (value === null || value === undefined || value === "") return null;
  if (metric === "rfam_id") return String(value);
  const number = Number(value);
  return Number.isFinite(number) ? number : null;
}

function addMetric(container, label, value, suffix = "") {
  if (value === null || value === undefined || value === "") return;
  const span = document.createElement("span");
  span.textContent = label + ": " + value + suffix;
  container.append(span);
}
