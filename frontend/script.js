const API_BASE = "http://localhost:5000";
let allOrfs = [];

function el(id) {
  return document.getElementById(id);
}

document.addEventListener("DOMContentLoaded", () => {

  el("dna-input").addEventListener("input", () => {
    const cleaned = el("dna-input").value.replace(/[^ACGTacgt]/g, "");
    el("seq-length").textContent = cleaned.length;
  });

  el("btn-example").addEventListener("click", async () => {
    try {
      const res  = await fetch(`${API_BASE}/api/example`);
      const data = await res.json();
      el("dna-input").value = data.sequence;
      el("dna-input").dispatchEvent(new Event("input"));
    } catch {
      showError("Impossible de charger l'exemple. Le serveur Flask est-il démarré sur le port 5000 ?");
    }
  });

  el("btn-clear").addEventListener("click", () => {
    el("dna-input").value = "";
    el("seq-length").textContent = "0";
    hideResults();
    hideError();
  });

  el("btn-analyze").addEventListener("click", analyzeSequence);
  el("dna-input").addEventListener("keydown", (e) => {
    if (e.ctrlKey && e.key === "Enter") analyzeSequence();
  });

  document.querySelectorAll(".filter-btn").forEach(btn => {
    btn.addEventListener("click", () => {
      document.querySelectorAll(".filter-btn").forEach(b => b.classList.remove("active"));
      btn.classList.add("active");
      renderOrfs(allOrfs, btn.dataset.filter);
    });
  });

});


async function analyzeSequence() {
  const seq = el("dna-input").value.trim();
  if (!seq) {
    showError("Veuillez entrer une séquence ADN.");
    return;
  }

  showLoader();
  hideError();
  hideResults();

  try {
    const response = await fetch(`${API_BASE}/api/analyze`, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ sequence: seq }),
    });

    if (!response.ok) {
      const errData = await response.json().catch(() => ({}));
      throw new Error(errData.error || `Erreur HTTP ${response.status}`);
    }

    const data = await response.json();
    if (data.error) throw new Error(data.error);
    renderResults(data);

  } catch (err) {
    showError(`Erreur : ${err.message}`);
  } finally {
    hideLoader();
  }
}


function renderResults(data) {
  if (!data) return;

  renderSummary(data.summary || {}, data.sequence_length || 0);
  renderBestOrf(data.best_orf || null);

  if (data.codon_frames) renderCodonFrames(data.codon_frames);

  allOrfs = data.orfs || [];
  renderOrfs(allOrfs, "all");

  renderMotifs(data.motifs || {});

  const resultsEl = el("results");
  if (resultsEl) {
    resultsEl.classList.remove("hidden");
    resultsEl.scrollIntoView({ behavior: "smooth", block: "start" });
  }
}


function renderCodonFrames(frames) {
  const sensCont     = el("frames-sens");
  const antisenssCont = el("frames-antisens");
  if (sensCont)      sensCont.innerHTML      = buildFramesHTML(frames.sens,     "sens");
  if (antisenssCont) antisenssCont.innerHTML = buildFramesHTML(frames.antisens, "antisens");
}

function buildFramesHTML(frameList, strandType) {
  if (!frameList || !frameList.length) {
    return `<p class="frames-empty">Aucun cadre disponible.</p>`;
  }

  return frameList.map(frame => {
    const codonsHtml = (frame.nts || [])
      .filter(n => n.index_in_codon === 0 && n.kind !== "offset" && n.kind !== "remainder")
      .map(n => {
        const idx  = frame.nts.indexOf(n);
        const trio = frame.nts.slice(idx, idx + 3);
        const cls  = `codon codon-${n.kind}`;
        const tip  = `${n.codon_seq} — codon #${n.codon_num} | pos.${n.pos}–${trio[2] ? trio[2].pos : "?"}`;
        const ntHtml = trio.map(t =>
          `<span class="codon-nt nt-${t.nt}">${t.nt}</span>`
        ).join("");
        return `<span class="${cls}" title="${tip}"><span class="codon-letters">${ntHtml}</span></span>`;
      }).join("");

    const offsetNts = (frame.nts || []).filter(n => n.kind === "offset");
    const offsetTilesHtml = offsetNts.length
      ? `<span class="frame-offset-nt">${offsetNts.map(() => `<span class="offset-nt">·</span>`).join("")}</span>`
      : "";

    const remNts = (frame.nts || []).filter(n => n.kind === "remainder");
    const remainderHtml = remNts.length
      ? `<span class="frame-remainder">${remNts.map(n => `<span class="remainder-nt nt-${n.nt}">${n.nt}</span>`).join("")}</span>`
      : "";

    const nbStart = frame.nb_start || 0;
    const nbStop  = frame.nb_stop  || 0;
    const total   = frame.nb_codons || 0;

    const statsHtml = `
      <div class="frame-stats">
        <span class="fstat-start">▶ ${nbStart} ATG</span>
        <span class="fstat-stop">■ ${nbStop} stop</span>
        <span>${total} cod.</span>
      </div>`;

    return `
      <div class="frame-row">
        <div class="frame-label">+${frame.frame}</div>
        <div class="codons-scroll">
          <div class="codons-track">${offsetTilesHtml}${codonsHtml}${remainderHtml}</div>
        </div>
        ${statsHtml}
      </div>`;
  }).join("");
}


function renderSummary(summary, seqLen) {
  const grid = el("summary-grid");
  if (!grid) return;

  const stats = [
    { label: "Longueur",     value: seqLen,                        sub: "nucléotides" },
    { label: "ORFs totaux",  value: summary.total_orfs || 0,       sub: "cadres de lecture" },
    { label: "Brin sens",    value: summary.sens_orfs || 0,        sub: "ORFs 5'→3'" },
    { label: "Antisens",     value: summary.antisens_orfs || 0,    sub: "ORFs" },
    { label: "Promoteurs",   value: summary.promoters_found || 0,  sub: "détectés" },
    { label: "Terminateurs", value: summary.terminators_found || 0, sub: "détectés" },
    { label: "Shine-D.",     value: summary.sd_found || 0,         sub: "sites SD" },
  ];

  grid.innerHTML = stats.map(s => `
    <div class="stat-card">
      <span class="stat-label">${s.label}</span>
      <span class="stat-value">${s.value}</span>
      <span class="stat-sub">${s.sub}</span>
    </div>`).join("");
}


function renderBestOrf(orf) {
  const card = el("best-orf-card");
  if (!card) return;

  if (!orf) {
    card.innerHTML = `<p class="empty-state">Aucun ORF trouvé dans cette séquence.</p>`;
    return;
  }

  const strandBadge = orf.strand === "sens"
    ? `<span class="badge badge-sens">5'→3' sens</span>`
    : `<span class="badge badge-antisens">Antisens</span>`;

  card.innerHTML = `
    <h3>★ Meilleur ORF — ${orf.length} nt</h3>
    <div class="orf-meta">
      ${strandBadge}
      <span class="badge badge-frame">Cadre +${orf.frame}</span>
      <span class="badge badge-stop">Stop : ${orf.codon_stop}</span>
      <span class="badge" style="background:var(--surface2);color:var(--text-dim);border:1px solid var(--border)">
        pos ${orf.start} → ${orf.end}
      </span>
      <span class="badge" style="background:var(--surface2);color:var(--text-dim);border:1px solid var(--border)">
        ${orf.nb_codons} codons
      </span>
    </div>
    <div class="seq-block-label">Séquence nucléotidique ADN (ATG … codon stop inclus)</div>
    <div class="seq-block dna">${formatSeq(orf.nucleotide_seq, 10)}</div>`;
}


function renderOrfs(orfs, filter) {
  const container = el("orfs-container");
  if (!container) return;

  const filtered = filter === "all" ? orfs : orfs.filter(o => o.strand === filter);

  if (!filtered.length) {
    container.innerHTML = `<p class="empty-state">Aucun ORF pour ce filtre.</p>`;
    return;
  }

  container.innerHTML = filtered.map((orf, idx) => {
    const strandBadge = orf.strand === "sens"
      ? `<span class="badge badge-sens">Sens</span>`
      : `<span class="badge badge-antisens">Antisens</span>`;

    const dnaDisplay = (orf.nucleotide_seq || "").length > 90
      ? orf.nucleotide_seq.slice(0, 90) + "…"
      : (orf.nucleotide_seq || "");

    return `
      <div class="orf-card">
        <div class="orf-card-header">
          <span class="orf-title">ORF #${idx+1} — ${orf.length} nt</span>
          <div style="display:flex;gap:5px;flex-wrap:wrap;justify-content:flex-end">
            ${strandBadge}
            <span class="badge badge-frame">+${orf.frame}</span>
          </div>
        </div>
        <div class="orf-coords">
          Pos : ${orf.start} → ${orf.end} &nbsp;|&nbsp;
          Stop : <span style="color:var(--accent3)">${orf.codon_stop}</span>
        </div>
        <div class="orf-dna">${dnaDisplay || "(vide)"}</div>
      </div>`;
  }).join("");
}


function renderMotifs(motifs) {
  renderPromoters(motifs.promoters || []);
  renderTerminators(motifs.terminators || []);
  renderShineDalgarno(motifs.shine_dalgarno || []);
}

function renderPromoters(items) {
  const list = el("promoters-list");
  if (!list) return;
  if (!items.length) {
    list.innerHTML = `<p class="empty-state" style="text-align:left;padding:8px 0">Aucun promoteur détecté.</p>`;
    return;
  }
  list.innerHTML = items.map((p, i) => `
    <div class="motif-item">
      <div class="motif-item-title">Promoteur #${i+1}</div>
      <p>Box -35 : <span class="motif-tag">${p.box_35.sequence}</span>
         — pos <span class="highlight">${p.box_35.position}</span></p>
      <p>Box -10 : <span class="motif-tag">${p.box_10.sequence}</span>
         — pos <span class="highlight">${p.box_10.position}</span></p>
      <p>Espaceur : <span class="highlight">${p.spacer_length}</span> nt</p>
    </div>`).join("");
}

function renderTerminators(items) {
  const list = el("terminators-list");
  if (!list) return;
  if (!items.length) {
    list.innerHTML = `<p class="empty-state" style="text-align:left;padding:8px 0">Aucun terminateur détecté.</p>`;
    return;
  }
  list.innerHTML = items.map((t, i) => `
    <div class="motif-item">
      <div class="motif-item-title">Terminateur #${i+1}</div>
      <p>Épingle : pos <span class="highlight">${t.hairpin.start}→${t.hairpin.end}</span>
         (tige <span class="highlight">${t.hairpin.stem_length}</span> pb,
          boucle <span class="highlight">${t.hairpin.loop_length}</span> nt)</p>
      <p>Tige 1 : <span class="motif-tag">${t.hairpin.stem1}</span>
         — Boucle : <span class="motif-tag">${t.hairpin.loop}</span>
         — Tige 2 : <span class="motif-tag">${t.hairpin.stem2}</span></p>
      <p>Poly-T : <span class="motif-tag" style="color:var(--accent3)">${t.poly_t.sequence}</span>
         — pos <span class="highlight">${t.poly_t.start}→${t.poly_t.end}</span></p>
    </div>`).join("");
}

function renderShineDalgarno(items) {
  const list = el("sd-list");
  if (!list) return;
  if (!items.length) {
    list.innerHTML = `<p class="empty-state" style="text-align:left;padding:8px 0">Aucune séquence SD détectée.</p>`;
    return;
  }
  list.innerHTML = items.map((sd, i) => `
    <div class="motif-item">
      <div class="motif-item-title">Site SD #${i+1}</div>
      <p>Motif : <span class="motif-tag" style="color:var(--accent2)">${sd.sd_sequence}</span>
         — pos <span class="highlight">${sd.sd_start}–${sd.sd_end}</span></p>
      <p>ATG associé : pos <span class="highlight">${sd.atg_position}</span>
         — distance : <span class="highlight">${sd.distance}</span> nt</p>
      <p>Dans un ORF connu : <span class="highlight">${sd.in_known_orf ? "✓ oui" : "✗ non"}</span></p>
    </div>`).join("");
}


function formatSeq(seq, blockSize = 10) {
  if (!seq) return "(vide)";
  const blocks = [];
  for (let i = 0; i < seq.length; i += blockSize) {
    blocks.push(seq.slice(i, i + blockSize));
  }
  return blocks.join(" ");
}

function showLoader()  { const l = el("loader");    if (l) l.classList.remove("hidden"); }
function hideLoader()  { const l = el("loader");    if (l) l.classList.add("hidden"); }
function hideResults() { const r = el("results");   if (r) r.classList.add("hidden"); }
function hideError()   {
  const e = el("error-box");
  if (e) { e.classList.add("hidden"); e.textContent = ""; }
}
function showError(msg) {
  const e = el("error-box");
  if (e) { e.textContent = msg; e.classList.remove("hidden"); }
}
