const searchInput = document.getElementById("searchInput");
const searchResults = document.getElementById("searchResults");
let models = [];

fetch("/data/models.json", { cache: "no-cache" })
  .then(response => {
    if (!response.ok) throw new Error("Could not load models.json");
    return response.json();
  })
  .then(data => {
    models = data;
    renderSearchResults();
  })
  .catch(error => {
    console.error(error);
    showMessage("Could not load model index.");
  });

function showMessage(message) {
  const p = document.createElement("p");
  p.textContent = message;
  searchResults.replaceChildren(p);
}

function addMetric(container, label, value, suffix = "") {
  if (value === null || value === undefined || value === "") return;
  const span = document.createElement("span");
  span.textContent = label + ": " + value + suffix;
  container.append(span);
}

function renderSearchResults() {
  const query = searchInput.value.trim().toUpperCase();
  searchResults.replaceChildren();
  if (query.length < 2) return;
  const matches = models.filter(model => {
    const rfamId = String(model.rfam_id || "").toUpperCase();
    const pdbId = String(model.pdb_id || "").toUpperCase();
    return rfamId.includes(query) || pdbId.includes(query);
  }).slice(0, 30);

  if (matches.length === 0) {
    showMessage("No models found for " + query + ".");
    return;
  }

  matches.forEach(model => {
    const result = document.createElement("a");
    result.className = "search-result-card";
    result.href = model.url;
    const info = document.createElement("div");
    const title = document.createElement("h3");
    title.textContent = model.rfam_id;
    const id = document.createElement("p");
    id.textContent = model.pdb_id ? "AF3 reference ID: " + model.pdb_id : "RNA model";
    info.append(title, id);
    const meta = document.createElement("div");
    meta.className = "search-meta";
    addMetric(meta, "AF3 reference pTM", model.ptm);
    addMetric(meta, "AF3 reference TM-similarity", model.tm_similarity);
    addMetric(meta, "AF3 reference length", model.length, " nt");
    result.append(info, meta);
    searchResults.append(result);
  });
}
searchInput.addEventListener("input", renderSearchResults);
