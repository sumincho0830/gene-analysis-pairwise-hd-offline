(() => {
  "use strict";

  const byId = id => document.getElementById(id);
  const status = byId("status");
  const data = window.SHARED_HVG_DATA;
  if (!data) {
    status.textContent = "Shared-HVG results are unavailable.";
    return;
  }
  window.SHARED_HVG_GENES = {};
  const cells = Object.keys(data.cells);
  const pairs = data.pairs.map(([cell, rna, protein, score, p, q, shared], id) => ({
    id, cell, rna, protein, score, p, q, shared,
  }));
  const ranked = [...pairs].sort((a, b) => a.p - b.p || b.score - a.score);
  const pairIndex = new Map(pairs.map(pair => [JSON.stringify([pair.cell, pair.rna, pair.protein]), pair]));
  const diagnosis = new Map();
  for (const [cell, rna, protein, ...stats] of data.diagnosis) {
    const key = JSON.stringify([cell, rna, protein]);
    if (!diagnosis.has(key)) diagnosis.set(key, []);
    diagnosis.get(key).push(stats);
  }
  const modulesOf = cell => [...new Set(pairs.filter(pair => pair.cell === cell).map(pair => pair.rna))];
  const label = name => name.replaceAll("_", " ").replace("MAIT gDT", "MAIT / γδ");
  const escape = value => String(value).replace(/[&<>"']/g, char => ({
    "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;",
  })[char]);
  const fmtP = p => p < .001 ? p.toExponential(2) : p.toFixed(4);
  const pairLabel = pair => `${label(pair.cell)} · RNA ${pair.rna} × Protein ${pair.protein}`;
  const pairSummary = pair => `${pairLabel(pair)} · weighted Jaccard ${pair.score.toFixed(4)} · permutation p ${fmtP(pair.p)} · q ${fmtP(pair.q)} · ${pair.shared} shared genes`;
  let selected = ranked[0];
  let active = "heatmap";
  let geneRows = [];
  let plotRevision = 0;
  const loadingGenes = new Map();
  const kmeSearchInput = byId("kme-search-genes");
  const kmeSearchResults = byId("kme-search-results");
  const kmeSearchStatus = byId("kme-search-status");
  let sharedGeneIndex;
  let searchRevision = 0;

  status.textContent = `One 9,000-gene list ranked over ${data.pooledProfiles} pooled profiles · ${cells.length} independently fitted cell-type networks · ${pairs.length.toLocaleString()} module pairs`;

  function replaceOptions(element, choices) {
    element.replaceChildren(...choices.map(([value, name]) => new Option(name, value)));
  }

  function download(source, name) {
    const anchor = Object.assign(document.createElement("a"), {href: source, download: name});
    document.body.append(anchor);
    anchor.click();
    anchor.remove();
  }

  function downloadCsv(rows, name) {
    const csv = rows.map(row => row.map(value => `"${String(value).replaceAll('"', '""')}"`).join(",")).join("\r\n");
    const url = URL.createObjectURL(new Blob(["\uFEFF", csv], {type:"text/csv;charset=utf-8"}));
    download(url, name);
    setTimeout(() => URL.revokeObjectURL(url), 1000);
  }

  function loadGenes(cell) {
    if (window.SHARED_HVG_GENES[cell]) return Promise.resolve(window.SHARED_HVG_GENES[cell]);
    if (!loadingGenes.has(cell)) {
      loadingGenes.set(cell, new Promise((resolve, reject) => {
        const script = document.createElement("script");
        script.src = data.cells[cell].matrix;
        script.onload = () => resolve(window.SHARED_HVG_GENES[cell]);
        script.onerror = () => {
          loadingGenes.delete(cell);
          script.remove();
          reject(new Error("The signed kME data could not be opened."));
        };
        document.head.append(script);
      }));
    }
    return loadingGenes.get(cell);
  }

  function indexSharedGenes() {
    if (!sharedGeneIndex) {
      sharedGeneIndex = Promise.all(cells.map(loadGenes)).then(sources => {
        const index = new Map();
        for (const [i, source] of sources.entries()) {
          const rnaColumns = new Map(source.rnaModules.map((module, column) => [module, 3 + column]));
          const proteinColumns = new Map(source.proteinModules.map((module, column) => [
            module, 3 + source.rnaModules.length + column,
          ]));
          for (const row of source.genes) {
            const [symbol, rna, protein] = row;
            const pair = pairIndex.get(JSON.stringify([cells[i], rna, protein]));
            if (!pair || !Number.isFinite(row[rnaColumns.get(rna)]) ||
                !Number.isFinite(row[proteinColumns.get(protein)])) continue;
            const gene = symbol.trim().toUpperCase();
            if (!index.has(gene)) index.set(gene, new Set());
            index.get(gene).add(pair.id);
          }
        }
        return index;
      }).catch(error => {
        sharedGeneIndex = null;
        throw error;
      });
    }
    return sharedGeneIndex;
  }

  async function suggestSharedGenes() {
    const value = kmeSearchInput.value;
    const prefix = value.match(/[^\s,;]+$/u)?.[0];
    const suggestions = byId("kme-search-suggestions");
    suggestions.replaceChildren();
    if (!prefix) return;
    try {
      const index = await indexSharedGenes();
      if (kmeSearchInput.value !== value) return;
      const completed = value.slice(0, -prefix.length);
      const existing = new Set(completed.toUpperCase().split(/[\s,;]+/u));
      const matches = [...index.keys()].filter(gene =>
        gene.startsWith(prefix.toUpperCase()) && !existing.has(gene)
      ).sort().slice(0, 24);
      replaceOptions(suggestions, matches.map(gene => [completed + gene, gene]));
    } catch {
      // Submitting the search reports a missing data file and allows retrying.
    }
  }

  async function searchSharedGenes(event) {
    event.preventDefault();
    const revision = ++searchRevision;
    const genes = [...new Set(kmeSearchInput.value.toUpperCase().split(/[\s,;]+/u).filter(Boolean))];
    const requireAll = byId("kme-search-mode").value === "all";
    kmeSearchResults.hidden = true;
    kmeSearchResults.replaceChildren();
    kmeSearchStatus.textContent = genes.length ? "Searching shared module members…" : "Enter one or more gene symbols.";
    if (!genes.length) return;
    try {
      const index = await indexSharedGenes();
      if (revision !== searchRevision) return;
      const matches = new Map();
      for (const gene of genes) {
        for (const id of index.get(gene) || []) {
          if (!matches.has(id)) matches.set(id, []);
          matches.get(id).push(gene);
        }
      }
      const results = ranked.filter(pair => matches.has(pair.id) &&
        (!requireAll || matches.get(pair.id).length === genes.length));
      if (!results.length) {
        kmeSearchStatus.textContent = "No module pairs match these shared gene symbols.";
        return;
      }
      kmeSearchStatus.textContent = results.length.toLocaleString() +
        (results.length === 1 ? " matching pair" : " matching pairs") + " · sorted by permutation p";
      kmeSearchResults.innerHTML = `<table aria-label="Pairs matching shared gene symbols">
        <thead><tr><th>Module pair</th><th>Matching shared genes</th><th>Weighted Jaccard</th><th>Permutation p</th><th>BH q</th></tr></thead>
        <tbody>${results.map(pair => `<tr>
          <td><button type="button" data-pair="${pair.id}" aria-current="${pair === selected}">${escape(pairLabel(pair))}</button></td>
          <td>${escape(matches.get(pair.id).join(", "))}</td><td>${pair.score.toFixed(4)}</td><td>${fmtP(pair.p)}</td><td>${fmtP(pair.q)}</td>
        </tr>`).join("")}</tbody></table>`;
      kmeSearchResults.hidden = false;
    } catch (error) {
      if (revision === searchRevision) kmeSearchStatus.textContent = error.message;
    }
  }

  function renderHeatmap() {
    const filter = byId("heatmap-cell").value;
    if (filter && filter !== selected.cell) selected = ranked.find(pair => pair.cell === filter);
    const group = filter ? [filter] : cells;
    const max = Math.max(...pairs.map(pair => pair.score));
    const columns = data.proteinModules.map(name => `<th scope="col">${escape(name)}</th>`).join("");
    const rows = group.flatMap(cell => modulesOf(cell).map(rna => {
      const values = data.proteinModules.map(protein => {
        const pair = pairIndex.get(JSON.stringify([cell, rna, protein]));
        if (!pair) return "<td>–</td>";
        const strength = max ? pair.score / max : 0;
        return `<td><button class="${pair===selected?"chosen":""}" type="button" data-pair="${pair.id}"
            title="${escape(pairSummary(pair))}" style="background:rgba(31,100,133,${(.05+.9*strength).toFixed(3)});color:${strength>.72?"#fff":"#182631"}">
            ${pair.score.toFixed(3)}</button></td>`;
      }).join("");
      return `<tr><th scope="row">${escape(label(cell))} · ${escape(rna)}</th>${values}</tr>`;
    })).join("");
    const host = byId("heatmap-matrix");
    const scroll = [host.scrollLeft, host.scrollTop];
    host.innerHTML = `<table aria-label="Weighted Jaccard by module pair"><thead><tr><th>Cell type · RNA module</th>${columns}</tr></thead><tbody>${rows}</tbody></table>`;
    [host.scrollLeft, host.scrollTop] = scroll;
    byId("heatmap-pair").textContent = pairSummary(selected);
  }

  function showPanel(panel) {
    active = panel;
    for (const button of document.querySelectorAll("[data-panel]")) {
      const visible = button.dataset.panel === panel;
      button.setAttribute("aria-pressed", String(visible));
      byId(button.dataset.panel).hidden = !visible;
    }
    if (panel === "heatmap") renderHeatmap();
    if (panel === "permutation") renderPermutation();
    if (panel === "kme") renderKme();
    if (panel === "qc") renderQc();
  }

  const plotTheme = {
    font: {family:"Arial, sans-serif",color:"#192631"},
    margin: {l:67,r:22,t:16,b:53},
    paper_bgcolor:"#fff", plot_bgcolor:"#f8fafc", height:440,
  };
  const options = {responsive:true, displaylogo:false, toImageButtonOptions:{format:"svg"}};

  function renderPermutation() {
    const host = byId("permutation-plot");
    const cutoff = Number(byId("p-cut").value);
    const threshold = 10 ** (-cutoff);
    byId("p-value").textContent = fmtP(threshold);
    const passing = ranked.filter(pair => pair.p <= threshold);
    const traces = [pairs.filter(pair => pair.p > threshold), passing].map((set, i) => ({
      x:set.map(pair=>pair.score), y:set.map(pair=>-Math.log10(pair.p)), customdata:set.map(pair=>pair.id),
      text:set.map(pair=>pairSummary(pair)), hovertemplate:"%{text}<extra></extra>",
      mode:"markers", type:"scatter", showlegend:false,
      marker:{color:i?"#236d93":"#a8b3bd",size:i?8:5,opacity:i?.9:.55},
    }));
    Plotly.react(host, traces, {
      ...plotTheme,
      xaxis:{title:"kME-weighted Jaccard",rangemode:"tozero",gridcolor:"#e3e8ec"},
      yaxis:{title:"−log₁₀(permutation p)",rangemode:"tozero",gridcolor:"#e3e8ec"},
      shapes:[{type:"line",xref:"paper",x0:0,x1:1,y0:cutoff,y1:cutoff,line:{color:"#5f7482",dash:"dash"}}],
    }, options).then(() => {
      if (host.hvgClickBound) return;
      host.on("plotly_click", event => {
        selected = pairs[event.points[0].customdata];
        showPanel("kme");
      });
      host.hvgClickBound = true;
    });
    byId("significant-caption").textContent = `${passing.length.toLocaleString()} of ${pairs.length.toLocaleString()} pairs meet p ≤ ${fmtP(threshold)}`;
    byId("significant-pairs").innerHTML = `<table><thead><tr><th>Module pair</th><th>Jaccard</th><th>Permutation p</th><th>BH q</th></tr></thead><tbody>
      ${passing.map(pair=>`<tr><td><button type="button" data-pair="${pair.id}">${escape(pairLabel(pair))}</button></td><td>${pair.score.toFixed(4)}</td><td>${fmtP(pair.p)}</td><td>${fmtP(pair.q)}</td></tr>`).join("")}</tbody></table>`;
  }

  function renderGeneTable() {
    const rows = geneRows.filter(row => row[3] === byId("gene-membership").value)
      .sort((a,b) => Math.min(Math.abs(b[1]),Math.abs(b[2])) - Math.min(Math.abs(a[1]),Math.abs(a[2])));
    byId("shared-genes").innerHTML = `<table><thead><tr><th>Gene</th><th>Protein signed kME</th><th>RNA signed kME</th></tr></thead><tbody>
      ${rows.map(([gene,x,y])=>`<tr><td>${escape(gene)}</td><td>${x.toFixed(4)}</td><td>${y.toFixed(4)}</td></tr>`).join("")}</tbody></table>`;
  }

  function renderDiagnosis(pair) {
    const rows = diagnosis.get(JSON.stringify([pair.cell, pair.rna, pair.protein])) || [];
    const r = value => Number.isFinite(value) ? value.toFixed(3) : "–";
    const q = value => Number.isFinite(value) ? fmtP(value) : "–";
    byId("pair-diagnosis").innerHTML = `<table><thead><tr><th>Contrast</th><th>RNA r</th><th>RNA q</th><th>Protein r</th><th>Protein q</th></tr></thead><tbody>
      ${rows.map(([contrast,rr,rq,pr,pq])=>`<tr><td>${escape(contrast)}</td><td>${r(rr)}</td><td>${q(rq)}</td><td>${r(pr)}</td><td>${q(pq)}</td></tr>`).join("")}</tbody></table>`;
  }

  async function renderKme() {
    const revision = ++plotRevision;
    const pair = selected;
    for (const button of kmeSearchResults.querySelectorAll("button[data-pair]")) {
      button.setAttribute("aria-current", String(Number(button.dataset.pair) === pair.id));
    }
    byId("kme-cell").value = pair.cell;
    replaceOptions(byId("rna-module"), modulesOf(pair.cell).map(name => [name,name]));
    replaceOptions(byId("protein-module"), data.proteinModules.map(name => [name,name]));
    byId("rna-module").value = pair.rna;
    byId("protein-module").value = pair.protein;
    const banner = byId("kme-pair");
    banner.textContent = pairSummary(pair);
    renderDiagnosis(pair);
    byId("gene-csv").disabled = true;
    byId("shared-genes").textContent = "Loading shared genes…";
    try {
      const source = await loadGenes(pair.cell);
      if (revision !== plotRevision || active !== "kme") return;
      const rnaIndex = 3 + source.rnaModules.indexOf(pair.rna);
      const proteinIndex = 3 + source.rnaModules.length + source.proteinModules.indexOf(pair.protein);
      geneRows = source.genes.flatMap(row => {
        const rnaMember = row[1] === pair.rna, proteinMember = row[2] === pair.protein;
        const x = row[proteinIndex], y = row[rnaIndex];
        if (!(rnaMember || proteinMember) || !Number.isFinite(x) || !Number.isFinite(y)) return [];
        return [[row[0], x, y, rnaMember && proteinMember ? "Shared module member" :
          rnaMember ? "RNA module only" : "Protein module only"]];
      });
      const traces = [
        ["Protein module only", "#3578B4", "circle", 5, .65],
        ["RNA module only", "#8D2876", "circle", 5, .65],
        ["Shared module member", "#DD6024", "triangle-up", 9, .95],
      ].map(([name, color, symbol, size, opacity]) => {
        const rows = geneRows.filter(row => row[3] === name);
        return {name, type:"scatter", mode:"markers", text:rows.map(row=>row[0]),
          x:rows.map(row=>row[1]), y:rows.map(row=>row[2]), marker:{color,symbol,size,opacity},
          hovertemplate:"%{text}<br>Protein kME %{x:.3f}<br>RNA kME %{y:.3f}<extra></extra>"};
      });
      Plotly.react(byId("kme-plot"), traces, {
        ...plotTheme, height:485,margin:{...plotTheme.margin,b:92},
        xaxis:{title:"Protein signed kME (CSF proteome)", range:[-1.03,1.03]},
        yaxis:{title:"RNA signed kME (cell-type pseudobulk)", range:[-1.03,1.03]},
        legend:{orientation:"h", x:0, y:-.26},
      }, options);
      renderGeneTable();
      byId("gene-csv").disabled = false;
    } catch (error) {
      if (revision === plotRevision) banner.textContent = error.message;
    }
  }

  function renderQc() {
    const cell = byId("qc-cell").value;
    const info = data.cells[cell];
    const stageSelect = byId("qc-stage"), artifactSelect = byId("qc-artifact");
    const previousStage = stageSelect.value, previousArtifact = artifactSelect.value;
    const stages = info.artifacts || {};
    replaceOptions(stageSelect, Object.keys(stages).map(key=>[key,key]));
    if (previousStage in stages) stageSelect.value = previousStage;
    const artifacts = stages[stageSelect.value] || {};
    replaceOptions(artifactSelect, Object.keys(artifacts).map(key=>[key,key]));
    if (previousArtifact in artifacts) artifactSelect.value = previousArtifact;
    byId("qc-summary").textContent = `${label(cell)} · ${info.samples} post-QC samples · ${info.features.toLocaleString()} genes · ${info.modules} modules`;
    const path = artifacts[artifactSelect.value];
    const host = byId("qc-viewer");
    if (!path) {host.textContent = "No saved output for this selection."; return}
    const isImage = path.endsWith(".webp"), isPlot = path.endsWith(".html");
    const action = isImage || isPlot ? `<button type="button" data-figure-export="${isImage?"pdf":"svg"}"
      data-figure-path="${escape(path)}" data-figure-name="${escape(cell+"_"+artifactSelect.value)}">${isImage?"Save PDF…":"Download SVG"}</button>` : "";
    const visual = isImage ? `<img src="${escape(path)}" alt="${escape(artifactSelect.value)}">`
      : isPlot ? `<iframe src="${escape(path)}" title="Interactive PCA"></iframe>` : "";
    host.innerHTML = `<div class="export"><a class="action" href="${escape(path)}" target="_blank">Open result</a>${action}</div>${visual}`;
  }

  for (const id of ["heatmap-cell","kme-cell","qc-cell"]) {
    const menu = byId(id);
    for (const cell of cells) menu.add(new Option(label(cell),cell));
  }
  document.querySelector("nav").addEventListener("click", event => {
    const panel = event.target.dataset.panel;
    if (panel) showPanel(panel);
  });
  byId("heatmap-cell").onchange = renderHeatmap;
  byId("heatmap-matrix").onclick = event => {
    const item = event.target.closest("[data-pair]");
    if (item) { selected = pairs[Number(item.dataset.pair)]; renderHeatmap(); }
  };
  byId("inspect-pair").onclick = () => showPanel("kme");
  byId("significant-pairs").onclick = event => {
    const item = event.target.closest("[data-pair]");
    if (item) { selected = pairs[Number(item.dataset.pair)]; showPanel("kme"); }
  };
  byId("p-cut").oninput = renderPermutation;
  byId("gene-membership").onchange = renderGeneTable;
  kmeSearchInput.addEventListener("input", suggestSharedGenes);
  byId("kme-search").addEventListener("submit", searchSharedGenes);
  byId("kme-search").addEventListener("reset", () => {
    searchRevision++;
    kmeSearchStatus.textContent = "";
    kmeSearchResults.hidden = true;
    kmeSearchResults.replaceChildren();
    byId("kme-search-suggestions").replaceChildren();
  });
  kmeSearchResults.addEventListener("click", event => {
    const button = event.target.closest("button[data-pair]");
    if (!button) return;
    selected = pairs[Number(button.dataset.pair)];
    byId("gene-membership").value = "Shared module member";
    renderKme();
  });
  byId("kme-cell").onchange = event => {
    selected = ranked.find(pair => pair.cell === event.target.value);
    renderKme();
  };
  for (const id of ["rna-module", "protein-module"]) {
    byId(id).onchange = () => {
      selected = pairIndex.get(JSON.stringify([byId("kme-cell").value, byId("rna-module").value, byId("protein-module").value]));
      renderKme();
    };
  }
  for (const id of ["qc-cell","qc-stage","qc-artifact"]) byId(id).onchange = renderQc;
  for (const key of ["permutation","kme"]) {
    byId(key+"-svg").onclick = async () => {
      try {
        const svg = await Plotly.toImage(byId(key+"-plot"), {format:"svg",width:1000,height:520});
        const suffix = key === "kme" ? "_" + [selected.cell,selected.rna,selected.protein].join("_") : "";
        download(svg, `shared_hvg9000_${key}${suffix}.svg`);
      } catch (error) { status.textContent = error.message; }
    };
  }
  byId("gene-csv").onclick = () => downloadCsv(
    [["gene_symbol","protein_signed_kME","rna_signed_kME","membership"], ...geneRows],
    `shared_hvg9000_${selected.cell}_${selected.rna}_${selected.protein}_genes.csv`,
  );
  function openKmeSearch() {
    showPanel("kme");
    kmeSearchInput.focus();
  }

  window.addEventListener("message", event => {
    if (event.source === window.parent && event.data?.type === "open-shared-hvg-kme-search") {
      openKmeSearch();
    }
  });
  if (location.hash === "#kme-search") openKmeSearch();
  else showPanel("heatmap");
})();
