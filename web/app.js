"use strict";
(() => {
  const d = POCKET_DATA,
    p = PocketEndpoints,
    f = PocketSeries,
    u = PocketUI,
    { escape: e, n, panel, table } = u;
  const focus = d.replay.residues.findIndex((r) => r.resname === "SER" && r.resid === 195),
    firstPair = d.replay.pocket_distances[0];
  const state = {
    residue: focus,
    view: "pocket",
    stage: "overlay",
    fit: 0,
    yaw: -0.58,
    pitch: 0.3,
    zoom: 1.29,
    cutoff: 0.4,
    category: "all",
    inShell: "all",
    sort: "final",
    query: "",
    page: 0,
    atomA: 2541,
    atomB: 3236,
    pairA: firstPair.a,
    pairB: firstPair.b,
    variant: "intermittent",
    frame: 0,
    seriesResidue: 0,
    replicaResidue: 0,
    windowStart: 0,
    windowStop: 5,
    windowStride: 1,
  };
  const nav = {
    distancechange: [
      "Distance-change map",
      "Domain distance changes",
      "Compare all nonlocal Cα pairs in the first and last recorded enzyme conformations.",
      PocketDomainContacts.view,
    ],
    retention: [
      "Reference contacts",
      "Reference contact retention",
      "Follow the fraction of each reference contact set retained in all 98 saved conformations.",
      PocketDomainContacts.retention,
    ],
    domains: [
      "Domain opening",
      "Adenylate kinase domain motion",
      "Follow the CORE, LID and NMP domains through a deposited closed-to-open conformational transition.",
      PocketDomains.view,
    ],
    reference: [
      "Reference landscape",
      "Closed and open reference fits",
      "Locate each recorded conformation by its independently fitted distances to both reference structures.",
      PocketDomains.landscape,
    ],
    coupling: [
      "Contact coupling",
      "Two-residue contact coupling",
      "Measure co-occurrence and lagged association within one recorded segment.",
      PocketCoupling.view,
    ],
    episodes: [
      "Contact episodes",
      "Recorded contact episodes",
      "Identify contiguous residue–ligand contact observations and see which episodes touch a recording boundary.",
      PocketEpisodes.view,
    ],
    subsampling: [
      "Window stability",
      "Window and sampling stability",
      "Change the frame window and stride to see how a measured contact varies within one continuous recording.",
      PocketWindows.view,
    ],
    recorded: [
      "Frame replay",
      "Recorded trajectory",
      "Explore 250 deposited tutorial frames in their acquisition order. Each view uses an alignment of 302 protein Cα atoms.",
      PocketPublic.replay,
    ],
    raster: [
      "Contact raster",
      "Contacts across frames",
      "Follow a residue through one continuous segment and examine its sensitivity to the contact cutoff.",
      PocketPublic.raster,
    ],
    motion: [
      "Pose & fluctuation",
      "Ligand pose and protein motion",
      "Inspect principal component scores for the fitted ligand and fluctuations of individual protein residues.",
      PocketPublic.motion,
    ],
    representatives: [
      "Representative frames",
      "Contact-state representatives",
      "Inspect observed conformations that represent distinct residue-contact patterns.",
      PocketPublic.states,
    ],
    structure: [
      "Structure",
      "The binding pocket",
      "Select a residue to find the heavy atoms that were closest to benzamidine in each deposited structure.",
      p.structure,
    ],
    contacts: [
      "Contact ledger",
      "Residue contacts",
      "Inspect the atom identities and distances behind every gained, lost or retained contact.",
      p.contacts,
    ],
    sensitivity: [
      "Cutoff sweep",
      "Contact sensitivity",
      "See which contacts change when the distance threshold moves.",
      p.sensitivity,
    ],
    alignment: [
      "Alignment",
      "Protein alignment",
      "Compare a whole-protein registration with a reference-pocket fit.",
      p.alignment,
    ],
    ligand: [
      "Ligand geometry",
      "Ligand geometry",
      "Compare atom motion, centroid displacement, internal bond lengths and symmetry-aware RMSD.",
      p.ligand,
    ],
    ruler: [
      "Atom ruler",
      "Atom-pair ruler",
      "Measure a named heavy-atom pair in both periodic boxes.",
      p.ruler,
    ],
    conformation: [
      "Bond angles & torsions",
      "Internal ligand geometry",
      "Follow signed angles across individual mapped bonds in the two deposited structures.",
      PocketMeasurements.angles,
    ],
    waters: [
      "Pocket waters",
      "Water-mediated proximity",
      "Inspect the water oxygen and both measured distances linking a ligand polar atom to a protein polar atom.",
      PocketMeasurements.waters,
    ],
    polar: [
      "Hydrogen bonds",
      "Hydrogen-bond geometry",
      "Inspect geometrically qualifying donor–hydrogen–acceptor triples in each deposited structure.",
      PocketPolar.view,
    ],
    network: [
      "Distance map",
      "Pocket distance map",
      "Inspect all 210 internal Cα distances among the 21 reference-pocket residues.",
      p.network,
    ],
    series: [
      "Frame viewer",
      "Saved frame explorer",
      "Step through generated coordinates and read the contact state at each saved time.",
      f.series,
    ],
    persistence: [
      "Persistence",
      "Contact persistence",
      "Inspect observed contact intervals, transition counts and sampling boundaries.",
      f.persistence,
    ],
    memory: [
      "Lagged retention",
      "Contact retention",
      "Count persistent contacts and returns after a gap at each sampled time lag.",
      PocketMeasurements.memory,
    ],
    fluctuation: [
      "Fluctuation",
      "Aligned fluctuations",
      "Trace protein fluctuations and ligand-pose statistics to a validated frame series.",
      f.fluctuation,
    ],
    cooccurrence: [
      "Co-occurrence",
      "Shared contacts",
      "Compare the frames in which two residues contact the same ligand.",
      f.cooccurrence,
    ],
    windows: [
      "Frame subsets",
      "Window and stride",
      "Examine how a different selection of saved frames changes a measurement.",
      f.windows,
    ],
    replicas: [
      "Replica comparison",
      "Between replicas",
      "Inspect every trajectory separately before comparing variation across matched recordings.",
      f.replicas,
    ],
    evidence: [
      "Evidence & files",
      "Evidence and downloads",
      "Open the standalone reports, recover the source files and check an artifact against its receipt.",
      evidence,
    ],
  };
  const groups = {
    domains: ["domains", "reference", "distancechange", "retention"],
    recorded: ["recorded", "raster", "motion", "representatives", "subsampling", "coupling", "episodes"],
    structure: [
      "structure",
      "contacts",
      "sensitivity",
      "alignment",
      "ligand",
      "conformation",
      "ruler",
      "network",
      "polar",
      "waters",
    ],
    series: ["series", "persistence", "memory", "fluctuation", "cooccurrence", "windows"],
    replicas: ["replicas"],
    evidence: ["evidence"],
  };
  let route = "structure";
  function evidence() {
    const ind = d.independent_distances,
      sm = d.smoke.qc;
    const receipts = {
      endpoint: d.endpoint,
      replay: d.replay_manifest,
      fixture: d.fixtures.intermittent.manifest,
      replicas: d.replica_manifest,
      smoke: d.smoke.manifest,
    };
    const files = [
      '<a href="../examples/public-trajectory/report.html">Published trajectory · standalone report</a>',
      '<a download href="downloads/public-trajectory.zip">Published trajectory measurements and independent checks ↓</a>',
      '<a download href="downloads/domain-motion.zip">Adenylate kinase domain motion, references and QCP checks ↓</a>',
      '<a download href="downloads/domain-contact-map.zip">All nonlocal enzyme distance pairs and reference contact curves ↓</a>',
      '<a download href="downloads/aligned-pocket-mmcif.zip">Two aligned pocket models (mmCIF), atom map and provenance ↓</a>',
      '<a href="../examples/adk/report.html">Adenylate kinase transition · standalone report</a>',
      '<a href="../examples/public-trajectory/report.html">Recorded ProLIF trajectory · standalone report</a>',
      '<a href="../examples/3ptb/report.html">Deposited endpoints · standalone report</a>',
      '<a href="../examples/trajectory/report.html">Intermittent synthetic series · standalone report</a>',
      '<a href="../examples/smoke/report.html">Bounded GROMACS execution · standalone report</a>',
      '<a download href="downloads/3ptb-endpoints.zip">3PTB endpoints, contacts, mapped coordinates and independent checks ↓</a>',
      '<a download href="downloads/fixture-series.zip">Six fixture series and three-replica measurements ↓</a>',
    ].join("");
    return (
      '<div class="split">' +
      panel("Case files", '<div class="files">' + files + "</div>") +
      panel(
        "Independent measurements",
        table(
          ["Check", "Observed"],
          [
            [
              "Nearest atom identities",
              ind.nearest_atom_pairs_identical + " / " + ind.residue_state_pairs,
            ],
            ["Maximum distance disagreement", e(ind.max_distance_error_nm.toExponential(3)) + " nm"],
            [
              "GROMACS initial / final for SER 195",
              n(ind.gromacs_distance_nm.initial) + " / " + n(ind.gromacs_distance_nm.final) + " nm",
            ],
            [
              "Bounded GROMACS " + e(sm.gromacs_version),
              sm.checkpoint_step +
                " steps · " +
                Object.values(sm.coordinate_frames_by_file).reduce((a, b) => a + b, 0) +
                " saved frame",
            ],
            ...Object.entries(d.reader_checks.formats).map(([k, v]) => [
              e(k.toUpperCase() + " topology reader"),
              v.validated_frames +
                " generated frames · max RMSD " +
                e(v.max_ligand_rmsd_nm.toExponential(2)) +
                " nm",
            ]),
          ],
        ),
      ) +
      '</div><div class="split spacer">' +
      panel(
        "Verify an output",
        '<p>Select a bundled receipt and a local output with its original filename. Your browser checks its size and SHA-256 digest on this device.</p><div class="formgrid">' +
          u.select(
            "receiptType",
            Object.keys(receipts).map((x) => [x, x]),
            state.receiptType || "endpoint",
            "Receipt",
          ) +
          '<label>Output file <input id="verify-file" type="file"></label></div><p role="status" id="file-status"></p><details><summary>Recorded output hashes</summary><pre>' +
          e(JSON.stringify(receipts[state.receiptType || "endpoint"].outputs, null, 2)) +
          "</pre></details>",
      ) +
      panel(
        "Source and units",
        '<p>The prepared 3PTB coordinates and run input are from Wouter Vervust, An Ghysels, Sina Safaei and Elias Wils, distributed under CC BY 4.0. Distances are measured in nanometres and frame times in picoseconds.</p><div class="files"><a href="https://doi.org/10.5281/zenodo.17062773">Prepared simulation deposit</a><a href="https://www.rcsb.org/structure/3PTB">3PTB experimental structure</a><a href="../DATA_SOURCES.md">Data terms and checksums</a><a href="../docs/reproduce.md">Reproduce these runs</a></div>',
      ) +
      "</div>"
    );
  }
  function activeReceipt() {
    return {
      endpoint: d.endpoint,
      replay: d.replay_manifest,
      fixture: d.fixtures.intermittent.manifest,
      replicas: d.replica_manifest,
      smoke: d.smoke.manifest,
    }[state.receiptType || "endpoint"];
  }
  function draw() {
    const lane = Object.keys(groups).find((k) => groups[k].includes(route)),
      [label, title, desc, render] = nav[route];
    const stamp =
      lane === "structure"
        ? "3PTB / Deposited endpoints"
        : lane === "series"
          ? "Generated examples / Validated trajectories"
          : lane === "replicas"
            ? "Matched windows / Generated replicas"
            : lane === "recorded"
              ? "ProLIF / Published tutorial trajectory"
              : lane === "domains"
                ? "Adenylate kinase / Recorded DIMS transition"
                : "Source records / Local verification";
    document.getElementById("heading").innerHTML =
      '<div class="stamp"><span class="stamp-line"></span>' +
      e(stamp) +
      '</div><div class="headline"><h1>' +
      e(title) +
      "</h1><p>" +
      e(desc) +
      "</p></div>";
    const tools = document.getElementById("tools");
    const laneFiles = {
      structure: ["Endpoint files", "3ptb-endpoints.zip"],
      recorded: ["Recorded frames", "public-trajectory.zip"],
      domains: ["Enzyme data", route === "retention" || route === "distancechange" ? "domain-contact-map.zip" : "domain-motion.zip"],
      series: ["Fixture series", "fixture-series.zip"],
      replicas: ["Replica files", "fixture-series.zip"],
      evidence: ["Endpoint files", "3ptb-endpoints.zip"],
    };
    const [fileLabel, archiveName] = laneFiles[lane];
    const topDownload = document.querySelector(".export-top");
    topDownload.href = "downloads/" + archiveName;
    topDownload.innerHTML = e(fileLabel) + ' <span aria-hidden="true">↓</span>';
    tools.className = "tool-nav";
    tools.innerHTML = groups[lane]
      .map(
        (k) =>
          '<a href="#' +
          k +
          '"' +
          (route === k ? ' aria-current="page"' : "") +
          ">" +
          e(nav[k][0]) +
          "</a>",
      )
      .join("");
    document.querySelectorAll("[data-lane]").forEach((a) => {
      if (a.dataset.lane === lane) a.setAttribute("aria-current", "page");
      else a.removeAttribute("aria-current");
    });
    document.getElementById("content").innerHTML = render(d, state);
    document.title = title + " · PocketTrace";
    const canvas = document.getElementById("molecule");
    const scene = canvas
      ? route === "series"
        ? PocketViewer.trajectoryScene(d.fixtures[state.variant], state.frame)
        : PocketViewer.endpointScene(d, state)
      : null;
    PocketViewer.mount(canvas, scene, state, (index) => {
      state.residue = index;
      draw();
    });
  }
  function fromHash() {
    const key = location.hash.slice(1).split("?")[0];
    if (key === "work") return;
    route = Object.hasOwn(nav, key) ? key : "structure";
    draw();
  }
  function set(key, value) {
    const numeric = new Set([
      "residue",
      "fit",
      "frame",
      "cutoff",
      "atomA",
      "atomB",
      "pairA",
      "pairB",
      "seriesResidue",
      "replicaResidue",
      "windowStart",
      "windowStop",
      "windowStride",
    ]);
    state[key] = numeric.has(key) ? Number(value) : value;
    if (key === "publicSegment") state.publicFrame = 0;
    if (["category", "query", "cutoff", "inShell", "sort"].includes(key)) state.page = 0;
    if (key === "variant") {
      state.frame = 0;
      state.windowStart = 0;
      state.windowStop = d.fixtures[value].frames.length;
      state.windowStride = 1;
    }
  }
  const root = document.getElementById("content");
  root.addEventListener("change", async (ev) => {
    const el = ev.target;
    if (el.id === "verify-file") {
      const file = el.files[0],
        target = document.getElementById("file-status"),
        expected = activeReceipt().outputs[file?.name];
      if (!file) return;
      if (!expected) {
        target.textContent = "This filename is absent from the selected receipt.";
        return;
      }
      if (file.size !== expected.bytes) {
        target.textContent = "The file size differs from the receipt.";
        return;
      }
      try {
        const hash = Array.from(
          new Uint8Array(await crypto.subtle.digest("SHA-256", await file.arrayBuffer())),
          (x) => x.toString(16).padStart(2, "0"),
        ).join("");
        target.textContent =
          hash === expected.sha256
            ? "Verified size and SHA-256 for " + file.name + "."
            : "The SHA-256 differs from the receipt.";
      } catch (error) {
        target.textContent = "Unable to read this file: " + error.message;
      }
      return;
    }
    if (!el.dataset.key || el.type === "search") return;
    const key = el.dataset.key;
    set(key, el.value);
    draw();
    root.querySelector('[data-key="' + key + '"]')?.focus({ preventScroll: true });
  });
  root.addEventListener("input", (ev) => {
    const el = ev.target;
    if (el.type !== "search") return;
    const pos = el.selectionStart;
    set("query", el.value);
    draw();
    const next = root.querySelector("input[type=search]");
    next.focus({ preventScroll: true });
    next.setSelectionRange(pos, pos);
  });
  root.addEventListener("click", (ev) => {
    const b = ev.target.closest("button");
    if (!b) return;
    const action = b.dataset.action,
      v = b.dataset.value;
    if (action === "recorded-frame") {
      state.publicFrame = Number(v);
      location.hash = "recorded";
      return;
    }
    if (b.dataset.key) {
      set(b.dataset.key, v);
      draw();
      return;
    }
    if (action === "residue") {
      state.residue = +v;
      if (route !== "structure") {
        location.hash = "structure";
        return;
      }
    }
    if (action === "page") state.page += +v;
    if (action === "step")
      state.frame = Math.max(
        0,
        Math.min(d.fixtures[state.variant].frames.length - 1, state.frame + Number(v)),
      );
    if (action === "zoom-in") state.zoom = Math.min(4, state.zoom * 1.24);
    if (action === "zoom-out") state.zoom = Math.max(0.45, state.zoom / 1.24);
    if (action === "reset-view") {
      state.yaw = -0.58;
      state.pitch = 0.3;
      state.zoom = 1.29;
    }
    if (action === "pair") [state.pairA, state.pairB] = v.split(",").map(Number);
    if (action === "atom-preset") {
      const atoms = d.replay.atom_map.atoms;
      if (v === "ser") {
        state.atomA = 2541;
        state.atomB = 3236;
      } else {
        state.atomA = atoms.find((a) => a.role === "ligand" && a.name === "N1").serial;
        state.atomB = atoms.find((a) => a.role === "ligand" && a.name === "C1").serial;
      }
    }
    if (action === "download-contacts") {
      const cols = [
        "residue",
        "source_index",
        "class",
        "cutoff_nm",
        "initial_nm",
        "final_nm",
        "delta_nm",
        "initial_protein_serial",
        "initial_ligand_serial",
        "final_protein_serial",
        "final_ligand_serial",
      ];
      u.download(
        "3ptb-filtered-contacts.tsv",
        cols,
        p
          .filtered(d, state)
          .map((r) => [
            u.res(r),
            r.index,
            p.classify(r, state.cutoff),
            state.cutoff,
            r.initial_nm,
            r.final_nm,
            r.delta_nm,
            r.initial_protein_serial,
            r.initial_ligand_serial,
            r.final_protein_serial,
            r.final_ligand_serial,
          ]),
      );
      return;
    }
    draw();
    if (!["residue", "pair"].includes(action))
      root
        .querySelector('button[data-action="' + action + '"][data-value="' + v + '"]')
        ?.focus({ preventScroll: true });
  });
  window.addEventListener("hashchange", fromHash);
  fromHash();
})();


// Load visit measurement only for the published GitHub Pages site.
if (window.location.origin === "https://vxxqv.github.io") {
  const analytics = document.createElement("script");
  analytics.src = "/assets/web-analytics.js";
  document.head.append(analytics);
}
