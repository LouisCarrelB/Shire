#!/usr/bin/env python3
"""
V7_all — PastML MPPA+F81 sur l'arbre COMPLET, backbone TTOL v5.1.

Comme V5_all mais utilise DATA_vf_v3 (daté via TTOL v5.1 Internal Labelled).

Outputs dans tree_small_v7_all/{GENE_ID}/ :
  simple_tree.nwk          arbre tronqué (TARGET_CLASSES), états pastML
  simple_tree.svg           visualisation tronquée
  simple_tree_named.svg     idem avec noms des nœuds internes
  full_tree_pastml.nwk      arbre complet avec états pastML (NHX)
  pastML/                   tous les outputs bruts de pastML
"""
import re, os, math, glob, sys, shutil, csv, subprocess, copy

sys.setrecursionlimit(50_000)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
BASE_DIR   = sys.argv[1] if len(sys.argv) > 1 else os.path.join(SCRIPT_DIR, "DATA_vf_v3")
VERSION    = sys.argv[2] if len(sys.argv) > 2 else "tree_small_v7_all"
SAME_LENGTH = (len(sys.argv) > 3 and sys.argv[3] == "samelen")
LOG_SCALE   = (len(sys.argv) > 4 and sys.argv[4] == "log")
# OUT_ROOT configurable via env SIMPLE_TREE_OUT (sinon SCRIPT_DIR/VERSION) pour
# ne pas écrire dans le repo pipeline/.
OUT_ROOT   = os.environ.get("SIMPLE_TREE_OUT") or os.path.join(SCRIPT_DIR, VERSION)
# pastml n'est PAS utilisé en mode asis ; on prend celui du PATH si présent.
PASTML_BIN = shutil.which("pastml") or "pastml"

COLORS = {
    "CAN":  "#3274B5",
    "ALT":  "#CD86C0",
    "BOTH": "#E8943A",
}
LABELS = {
    "CAN":  "Presence",
    "ALT":  "Absence",
    "BOTH": "Potentially spliced",
}
# Labels pour le mutuellement exclusif (mode m) : les 3 etats sont de vraies
# formes d'exon, pas presence/absence.
LABELS_MEX = {"CAN": "CAN", "ALT": "ALT", "BOTH": "BOTH"}

TARGET_CLASSES = {
    "Primates", "Rodentia", "Carnivora", "Chiroptera", "Perissodactyla",
    "Lagomorpha", "Eulipotyphla", "Afrotheria", "Xenarthra", "Monotremata",
    "Metatheria", "Sirenia",
    "Passeriformes", "Galliformes", "Anseriformes", "Accipitriformes",
    "Charadriiformes", "Gruiformes", "Piciformes", "Strigiformes",
    "Psittaciformes", "Coraciiformes",
    "Lepidosauria", "Archelosauria",
    "Anura", "Caudata", "Gymnophiona",
    "Selachii", "Batoidea", "Cyclostomata", "Teleostei",
    "Diptera", "Lepidoptera", "Coleoptera", "Hymenoptera", "Hemiptera",
    "Orthoptera", "Blattodea", "Odonata", "Ephemeroptera", "Trichoptera",
    "Araneae", "Acari", "Scorpiones", "Opiliones", "Pseudoscorpiones",
    "Decapoda", "Amphipoda", "Isopoda", "Branchiopoda",
    "Chilopoda", "Diplopoda",
    "Gastropoda", "Bivalvia", "Cephalopoda",
    "Polychaeta", "Oligochaeta",
    "Chromadorea",
    "Asteroidea", "Holothuroidea", "Echinodermata",
    "Saccoglossus", "Branchiostoma",
    "Magnoliopsida", "Liliopsida", "Embryophyta", "Mesangiospermae",
    "Ascomycota", "Basidiomycota",
    # Genres individuels à afficher séparément
    "Acrossocheilus", "Aspidoscelis", "Aythya", "Barbus", "Bartramia",
    "Carassius", "Chloroceryle", "Eublepharis", "Falco", "Gallinago",
    "Gavialis", "Histrionicus", "Jacana", "Morus", "Naso",
    "Paracanthobrama", "Podarcis", "Pseudorasbora", "Pygoscelis",
    "Sceloporus", "Schizothorax", "Scophthalmus", "Setophaga",
    "Sinocyclocheilus", "Trogon", "Urocolius",
}

DISPLAY = {"Saccoglossus": "Hemichordata", "Branchiostoma": "Cephalochordata"}

# ── Node ──────────────────────────────────────────────────────────────────────
class Node:
    def __init__(self, name="", length=1.0, presence=None):
        self.name          = name
        self.length        = float(length)
        self.presence      = presence
        self.ml_state      = None
        self.ml_confidence = None
        self.counts        = {}
        self.children      = []
        self.mya           = 0.0
        self._angle        = 0.0
        self._r            = 0.0

    def is_leaf(self):      return not self.children
    def color(self):        return COLORS.get(self.ml_state, COLORS.get(self.presence, "#999"))
    def display_name(self): return DISPLAY.get(self.name, self.name)

# ── Parser NHX ────────────────────────────────────────────────────────────────
def parse_nhx(s):
    s = s.strip().rstrip(";"); pos = [0]
    def _node():
        nd = Node()
        if pos[0] < len(s) and s[pos[0]] == "(":
            pos[0] += 1; nd.children.append(_node())
            while pos[0] < len(s) and s[pos[0]] == ",":
                pos[0] += 1; nd.children.append(_node())
            pos[0] += 1
        m = re.match(r"[^:,()\[\]]*", s[pos[0]:]); nd.name = m.group(0).strip(); pos[0] += len(m.group(0))
        if pos[0] < len(s) and s[pos[0]] == ":":
            pos[0] += 1; m = re.match(r"[0-9.eE+\-]+", s[pos[0]:])
            if m: nd.length = float(m.group(0)); pos[0] += len(m.group(0))
        if pos[0] < len(s) and s[pos[0]] == "[":
            end = s.index("]", pos[0]); m = re.search(r"Presence=([A-Z_]+)", s[pos[0]:end])
            if m: nd.presence = m.group(1)
            pos[0] = end + 1
        return nd
    return _node()

# ── Serialisation ─────────────────────────────────────────────────────────────
def to_plain_newick(nd):
    """Newick standard (sans NHX) pour pastML."""
    if nd.is_leaf():
        return f"{nd.name}:{nd.length:.4f}"
    ch = ",".join(to_plain_newick(c) for c in nd.children)
    return f"({ch}){nd.name or ''}:{nd.length:.4f}"

def to_nhx_pastml(nd):
    """Newick NHX avec ml_state pour full_tree_pastml.nwk."""
    state = nd.ml_state or nd.presence or "ALT"
    nhx   = f"[&&NHX:Presence={state}]"
    if nd.is_leaf():
        return f"{nd.name}:{nd.length:.4f}{nhx}"
    ch = ",".join(to_nhx_pastml(c) for c in nd.children)
    return f"({ch}){nd.name or ''}:{nd.length:.4f}{nhx}"

def to_newick(nd):
    if nd.is_leaf(): return f"{nd.display_name()}:{nd.length:.2f}"
    ch = ",".join(to_newick(c) for c in nd.children)
    return f"({ch}){nd.name}:{nd.length:.2f}"

# ── PastML ────────────────────────────────────────────────────────────────────
def run_pastml(root, pastml_dir):
    """
    Lance pastML sur l'arbre, lit les états, les assigne aux nœuds.
    Retourne le dict node_name → (ml_state, ml_confidence).
    """
    os.makedirs(pastml_dir, exist_ok=True)

    # 1. Écrire l'arbre sans NHX (pastML lit newick standard)
    tree_path  = os.path.join(pastml_dir, "input_tree.nwk")
    annot_path = os.path.join(pastml_dir, "annotation.tsv")

    with open(tree_path, "w") as f:
        f.write(to_plain_newick(root) + ";\n")

    # 2. Écrire l'annotation depuis les Presence des feuilles
    with open(annot_path, "w") as f:
        f.write("ID\tstate\n")
        for nd in _iter_leaves(root):
            state = "Presence" if nd.presence in ("CAN", "BOTH") else "Absence"
            f.write(f"{nd.name}\t{state}\n")

    # 3. Lancer pastML
    n_leaves = sum(1 for _ in _iter_leaves(root))
    rec_limit = max(10_000, n_leaves * 10)
    cmd = [
        PASTML_BIN,
        "--tree", tree_path,
        "--data", annot_path,
        "--columns", "state",
        "--prediction_method", "MPPA",
        "--model", "F81",
        "--work_dir", pastml_dir,
        "--recursion_limit", str(rec_limit),
    ]
    print(f"    Running pastML ({n_leaves} feuilles)...", flush=True)
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"    [WARN] pastML stderr: {result.stderr[-500:]}")

    # 4. Lire combined_ancestral_states.tab
    node_states = {}
    states_path = os.path.join(pastml_dir, "combined_ancestral_states.tab")
    if os.path.isfile(states_path):
        with open(states_path) as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                raw = row.get("state", "").strip()
                # MPPA peut retourner plusieurs états séparés par ','
                vals = [v.strip() for v in raw.split(",") if v.strip()]
                if len(vals) > 1:
                    state = "BOTH"
                elif vals:
                    state = "CAN" if vals[0] == "Presence" else "ALT"
                else:
                    state = "ALT"
                node_states[row["node"]] = state
    else:
        print(f"    [WARN] combined_ancestral_states.tab introuvable dans {pastml_dir}")

    # 5. Lire marginal_probabilities pour la confiance
    node_conf = {}
    for prob_path in glob.glob(os.path.join(pastml_dir, "marginal_probabilities.*.tab")):
        with open(prob_path) as f:
            reader = csv.DictReader(f, delimiter="\t")
            cols = reader.fieldnames or []
            state_cols = [c for c in cols if c != "node"]
            for row in reader:
                try:
                    probs = [float(row[c]) for c in state_cols if row.get(c)]
                    node_conf[row["node"]] = max(probs) if probs else None
                except (ValueError, KeyError):
                    pass
        break  # un seul fichier marginal

    # 6. Assigner ml_state et ml_confidence sur tous les nœuds
    def _assign(nd):
        name = nd.name
        if name in node_states:
            nd.ml_state      = node_states[name]
            nd.ml_confidence = node_conf.get(name)
        else:
            # feuille non dans la table → utiliser presence directement
            nd.ml_state = "CAN" if nd.presence in ("CAN", "BOTH") else "ALT"
            nd.ml_confidence = 1.0
        for c in nd.children:
            _assign(c)

    _assign(root)
    print(f"    pastML OK : {len(node_states)} nœuds annotés", flush=True)
    return node_states

# ── Comptage, pruning, collapse ───────────────────────────────────────────────
def count_ml_leaves(node):
    c = {"CAN": 0, "ALT": 0, "BOTH": 0}
    if node.is_leaf():
        if node.ml_state in c:   c[node.ml_state] += 1
        elif node.presence in c: c[node.presence]  += 1
    else:
        for ch in node.children:
            for k, v in count_ml_leaves(ch).items(): c[k] += v
    return c

def has_target(n):
    if n.name in TARGET_CLASSES: return True
    return any(has_target(c) for c in n.children)

def prune_for_vis(n):
    if n.name in TARGET_CLASSES:
        n.counts   = count_ml_leaves(n)
        n.children = []
        return n
    if not has_target(n):
        n.counts   = count_ml_leaves(n)
        n.children = []
        return n
    if n.is_leaf():
        n.counts = count_ml_leaves(n)
        return n
    pruned = [c for c in (prune_for_vis(ch) for ch in n.children) if c is not None]
    if not pruned: return None
    n.children = pruned
    return n

def collapse_singles(n, keep=None):
    if n.is_leaf(): return n
    n.children = [collapse_singles(c, keep) for c in n.children]
    if len(n.children) == 1 and n.name != keep:
        child = n.children[0]; child.length += n.length
        child.ml_state      = child.ml_state      or n.ml_state
        child.ml_confidence = child.ml_confidence or n.ml_confidence
        child.presence      = child.presence      or n.presence
        return child
    return n

# ── Layout circulaire ─────────────────────────────────────────────────────────
def get_leaves(nd):
    return [nd] if nd.is_leaf() else [l for c in nd.children for l in get_leaves(c)]

def assign_layout(root, r_max=500.0, root_mya=None):
    leaves = get_leaves(root); n = len(leaves)
    for i, lf in enumerate(leaves):
        lf._angle = -math.pi / 2 + (i + 0.5) * 2 * math.pi / n
    def _angles(nd):
        if nd.is_leaf(): return
        for c in nd.children: _angles(c)
        a = [c._angle for c in nd.children]; nd._angle = (min(a) + max(a)) / 2
    _angles(root)
    def _radii(nd, cum=0.0):
        nd._r = cum + nd.length
        for c in nd.children: _radii(c, nd._r)
    _radii(root)
    r_actual = max(lf._r for lf in leaves) or 1.0
    if LOG_SCALE and root_mya and root_mya > 1:
        # Rayon = fonction LOG de l'âge (Ma avant présent) : dilate les
        # divergences récentes, comprime les profondes. age = root_mya - profondeur.
        denom = math.log(root_mya + 1.0)
        def _logr(nd):
            age = max(0.0, root_mya - nd._r)
            nd._r = r_max * (denom - math.log(age + 1.0)) / denom
            for c in nd.children: _logr(c)
        _logr(root)
    else:
        scale = r_max / r_actual
        def _scale(nd):
            nd._r *= scale
            for c in nd.children: _scale(c)
        _scale(root)
    if SAME_LENGTH:
        # on garde les longueurs de branches ; on aligne SEULEMENT les feuilles
        for lf in leaves:
            lf._r = r_max

# ── SVG ───────────────────────────────────────────────────────────────────────
def _xy(cx, cy, r, a): return cx + r * math.cos(a), cy + r * math.sin(a)

def _arc_path(cx, cy, r, a1, a2):
    x1, y1 = _xy(cx, cy, r, a1); x2, y2 = _xy(cx, cy, r, a2)
    da = (a2 - a1) % (2 * math.pi)
    large = 1 if da > math.pi else 0
    return f"M{x1:.2f},{y1:.2f} A{r:.2f},{r:.2f} 0 {large},1 {x2:.2f},{y2:.2f}"

def _pie_r(counts, k=1.0):
    return k * max(12, min(60, 6 + 12 * math.log(sum(counts.values()) + 1)))

def _pie_svg(cx, cy, r, counts):
    total = sum(counts.values())
    if total == 0:
        return [f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="{r}" fill="#999"/>']
    slices = [(k, COLORS[k], counts.get(k, 0)) for k in ("CAN", "ALT", "BOTH") if counts.get(k, 0)]
    if len(slices) == 1:
        return [f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="{r}" fill="{slices[0][1]}" stroke="white" stroke-width="1.2"/>']
    elems = []; angle = -math.pi / 2
    for _, col, count in slices:
        sweep = 2 * math.pi * count / total; end = angle + sweep
        x1, y1 = cx + r * math.cos(angle), cy + r * math.sin(angle)
        x2, y2 = cx + r * math.cos(end),   cy + r * math.sin(end)
        large = 1 if sweep > math.pi else 0
        elems.append(f'<path d="M{cx:.2f},{cy:.2f} L{x1:.2f},{y1:.2f} A{r},{r} 0 {large},1 {x2:.2f},{y2:.2f} Z" fill="{col}" stroke="white" stroke-width="0.4"/>')
        angle = end
    elems.append(f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="{r}" fill="none" stroke="#aaa" stroke-width="0.7"/>')
    return elems

def make_svg(root, gene_id, root_mya, event_id="", show_node_names=False, emergence_clade=None, emergence_date=None, derived_exon=None):
    n_leaves = len(get_leaves(root))
    size = max(1300, n_leaves * 74); cx = cy = size / 2

    # Échelle proportionnelle à la taille de l'arbre : sc pour tout le texte / la
    # légende / l'étoile, sc_pie (plafonné) pour les pastilles afin qu'elles ne se
    # chevauchent pas sur les arbres denses. Les plots ~2300 px restent à sc=1.
    # La marge (pour les noms de feuilles) suit sc pour que les labels agrandis
    # tiennent dans le canevas au lieu d'être rognés.
    sc = min(3.0, max(1.0, size / 2300.0))
    r_max = size / 2 - 470 * sc
    assign_layout(root, r_max, root_mya)
    lines = []

    spacing = 2 * math.pi * r_max / max(1, n_leaves)
    sc_pie = min(sc, max(1.0, spacing / 120.0))

    # Anneaux d'âge. En échelle LOG : ticks log-espacés (1,3,10,...) placés par
    # la même transformation log que les rayons. Sinon : tous les 100 Ma (linéaire).
    if LOG_SCALE and root_mya and root_mya > 1:
        _denom = math.log(root_mya + 1.0)
        _ticks = [tk for tk in (1, 3, 10, 30, 100, 300, 1000, 3000) if tk < root_mya]
        _ring_r = lambda tk: r_max * (_denom - math.log(tk + 1.0)) / _denom
    else:
        _ticks = list(range(100, int(root_mya) + 1, 100))
        _ring_r = lambda tk: r_max * (root_mya - tk) / root_mya
    for tk in _ticks:
        ring_r = _ring_r(tk)
        if ring_r > 5:
            lines.append(f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="{ring_r:.2f}" fill="none" stroke="#ddd" stroke-width="{0.8*sc:.2f}" stroke-dasharray="5,4"/>')
            lx, ly = _xy(cx, cy, ring_r, math.radians(-45))
            lines.append(f'<text x="{lx:.2f}" y="{ly:.2f}" font-size="{26*sc:.0f}" font-family="Arial,sans-serif" fill="#bbb" dominant-baseline="middle" text-anchor="middle">{tk} Ma</text>')

    def _draw(nd):
        if nd.is_leaf(): return
        ca = sorted(c._angle for c in nd.children)
        if len(nd.children) > 1:
            lines.append(f'<path d="{_arc_path(cx, cy, nd._r, ca[0], ca[-1])}" stroke="{nd.color()}" stroke-width="{1.6*sc:.2f}" fill="none"/>')
        for c in nd.children:
            x1, y1 = _xy(cx, cy, nd._r, c._angle); x2, y2 = _xy(cx, cy, c._r, c._angle)
            lines.append(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" stroke="{c.color()}" stroke-width="{2.0*sc:.2f}"/>')
            _draw(c)
    _draw(root)

    star_lines = []; star_labeled = set()
    # points d'état sur les nœuds internes (couleur = état, aucune inférence)
    def _dots(nd):
        if nd.is_leaf(): return
        if nd.ml_state:
            x, y = _xy(cx, cy, nd._r, nd._angle)
            lines.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{6*sc:.1f}" fill="{nd.color()}" stroke="white" stroke-width="{1*sc:.1f}"/>')
        for c in nd.children: _dots(c)
    _dots(root)

    # ★ = émergence lue dans dating.txt (aucune inférence). Si le clade est
    # au niveau/au-dessus de la racine, on place l'étoile à la racine.
    emg = None
    def _find(nd):
        nonlocal emg
        if emg is not None: return
        if emergence_clade and nd.name == emergence_clade: emg = nd; return
        for c in nd.children: _find(c)
    _find(root)
    if emg is None: emg = root
    ex, ey = _xy(cx, cy, emg._r, emg._angle); ang = emg._angle
    deg = math.degrees(ang); anchor = "start" if -90 <= deg <= 90 else "end"
    star_labeled.add(id(emg))
    if derived_exon:
        # MEX : l'étoile marque l'apparition de l'exon dérivé (CAN/ALT) au clade daté
        lbl = f"{derived_exon} apparition"
        if emergence_clade: lbl += f" — {emergence_clade}"
    else:
        lbl = emergence_clade or emg.name or "root"
    if emergence_date: lbl += f" — {emergence_date}"

    EMG_FONT = 56 * sc
    lbl_w = len(lbl) * EMG_FONT * 0.55  # largeur approx du texte
    sx0, sy0 = ex + 30*sc*math.cos(ang), ey + 30*sc*math.sin(ang)  # position radiale de base

    # obstacles = pastilles + noms des feuilles (ce que le label ne doit pas recouvrir).
    # Chaque nom de feuille s'étend radialement : on l'échantillonne par plusieurs
    # cercles le long de son emprise pour bien détecter les croisements.
    obstacles = []
    for lf in get_leaves(root):
        pr = _pie_r(lf.counts, sc_pie); gap = 20*sc_pie
        px, py = _xy(cx, cy, lf._r + pr + gap, lf._angle)
        obstacles.append((px, py, pr))
        rs = lf._r + 2*pr + gap + 14*sc
        llen = len(lf.display_name()) * (40*sc) * 0.55
        hh = 40*sc*0.6
        for j in range(5):
            rr = rs + llen * j / 4.0
            tx, ty = _xy(cx, cy, rr, lf._angle)
            obstacles.append((tx, ty, hh))

    def _box(bx, by):
        x0, x1 = (bx, bx + lbl_w) if anchor == "start" else (bx - lbl_w, bx)
        return (x0, by - EMG_FONT*0.6, x1, by + EMG_FONT*0.6)

    def _n_overlap(bx, by):
        b = _box(bx, by); n = 0
        for (ox, oy, orr) in obstacles:
            nx = min(max(ox, b[0]), b[2]); ny = min(max(oy, b[1]), b[3])
            if (nx - ox)**2 + (ny - oy)**2 < orr*orr: n += 1
        return n

    # On cherche une position sans chevauchement : d'abord un décalage perpendiculaire
    # à la branche, puis un recul radial vers le centre (zone vide de l'arbre) si besoin.
    pxu, pyu = -math.sin(ang), math.cos(ang)       # perpendiculaire à la branche
    rxu, ryu = -math.cos(ang), -math.sin(ang)      # vers le centre
    base = EMG_FONT * 0.9
    cands = sorted(((p, r) for p in range(-5, 6) for r in range(0, 7)),
                   key=lambda c: c[0]*c[0] + 1.3*c[1]*c[1])
    best_pos, best_n = (sx0, sy0), None
    for (p, r) in cands:
        bx = sx0 + pxu*base*p + rxu*base*r
        by = sy0 + pyu*base*p + ryu*base*r
        if math.hypot(bx - cx, by - cy) < 0.12 * r_max:
            continue  # trop près du centre
        n = _n_overlap(bx, by)
        if best_n is None or n < best_n:
            best_n, best_pos = n, (bx, by)
        if best_n == 0:
            break
    sx, sy = best_pos

    if math.hypot(sx - sx0, sy - sy0) > 2:  # trait de liaison étoile → label déplacé
        star_lines.append(f'<line x1="{ex:.2f}" y1="{ey:.2f}" x2="{sx:.2f}" y2="{sy:.2f}" stroke="#B8860B" stroke-width="{1.6*sc:.2f}" stroke-dasharray="4,3"/>')
    star_lines.append(f'<text x="{ex:.2f}" y="{ey:.2f}" font-size="{84*sc:.0f}" font-family="Arial,sans-serif" fill="#FFD700" stroke="#B8860B" stroke-width="{0.9*sc:.2f}" dominant-baseline="middle" text-anchor="middle">★</text>')
    star_lines.append(f'<text x="{sx:.2f}" y="{sy:.2f}" font-size="{EMG_FONT:.0f}" font-family="Arial,sans-serif" fill="#222" dominant-baseline="middle" text-anchor="{anchor}" font-weight="bold">{lbl}</text>')

    if show_node_names:
        def _names(nd):
            if nd.is_leaf(): return
            if nd.name and id(nd) not in star_labeled:
                x, y = _xy(cx, cy, nd._r, nd._angle)
                deg = math.degrees(nd._angle); anchor = "start" if -90 <= deg <= 90 else "end"
                ox, oy = x + 8*sc*math.cos(nd._angle), y + 8*sc*math.sin(nd._angle)
                lines.append(f'<text x="{ox:.2f}" y="{oy:.2f}" font-size="{26*sc:.0f}" font-family="Arial,sans-serif" fill="#555" dominant-baseline="middle" text-anchor="{anchor}" font-style="italic">{nd.name}</text>')
            for c in nd.children: _names(c)
        _names(root)

    for lf in get_leaves(root):
        pie_r = _pie_r(lf.counts, sc_pie); pie_gap = 20*sc_pie
        x, y = _xy(cx, cy, lf._r + pie_r + pie_gap, lf._angle)
        for elem in _pie_svg(x, y, pie_r, lf.counts): lines.append(elem)
        lx, ly = _xy(cx, cy, lf._r + 2*pie_r + pie_gap + 14*sc, lf._angle)
        deg = math.degrees(lf._angle)
        anchor, rot = ("start", deg) if -90 <= deg <= 90 else ("end", deg + 180)
        lines.append(f'<text x="{lx:.2f}" y="{ly:.2f}" transform="rotate({rot:.1f},{lx:.2f},{ly:.2f})" font-size="{40*sc:.0f}" font-family="Arial,sans-serif" fill="#333" dominant-baseline="middle" text-anchor="{anchor}">{lf.display_name()}</text>')

    # ── Légende des états (haut-gauche), sans en-tête, aussi grande que possible ──
    lx0, ly0 = 200*sc, 64*sc
    leg_r, leg_font, leg_step = 30*sc, 60*sc, 88*sc
    for i, (key, col) in enumerate(COLORS.items()):
        iy = ly0 + i * leg_step
        lines.append(f'<circle cx="{lx0+leg_r:.1f}" cy="{iy:.1f}" r="{leg_r:.1f}" fill="{col}"/>')
        lines.append(f'<text x="{lx0+2*leg_r+18*sc:.1f}" y="{iy + leg_font*0.34:.0f}" font-size="{leg_font:.0f}" font-family="Arial,sans-serif" fill="{col}">{LABELS[key]}</text>')

    # ── Légende de taille (haut-droite) : 3 bulles ──
    rx0 = size - 200*sc
    lines.append(f'<text x="{rx0:.1f}" y="{ly0-24*sc:.1f}" font-size="{46*sc:.0f}" font-weight="bold" font-family="Arial,sans-serif" fill="#333" text-anchor="end">Number of genera</text>')
    size_entries = [(1, "1"), (25, "25"), (200, "200")]
    cx_pie = rx0 - 130*sc_pie; step = 80*sc_pie
    circles_y = [ly0 + 44*sc_pie + i*step for i in range(len(size_entries))]
    for (n_sp, _), cy_c in zip(reversed(size_entries), reversed(circles_y)):
        r_ex = _pie_r({"CAN": n_sp}, sc_pie)
        lines.append(f'<circle cx="{cx_pie:.1f}" cy="{cy_c:.1f}" r="{r_ex:.1f}" fill="#ccc" stroke="#666" stroke-width="{1.2*sc:.2f}"/>')
    for (n_sp, label), cy_c in zip(size_entries, circles_y):
        r_ex = _pie_r({"CAN": n_sp}, sc_pie)
        lines.append(f'<text x="{cx_pie+r_ex+12*sc_pie:.1f}" y="{cy_c+8*sc_pie:.1f}" font-size="{42*sc_pie:.0f}" font-family="Arial,sans-serif" fill="#444">{label}</text>')

    lines.extend(star_lines)

    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{size}" height="{size}" viewBox="0 0 {size} {size}">\n'
            f'<rect width="{size}" height="{size}" fill="white"/>\n'
            + "\n".join(lines) + "\n</svg>\n")

# ── Helpers ───────────────────────────────────────────────────────────────────
def _iter_leaves(nd):
    if nd.is_leaf(): yield nd
    else:
        for c in nd.children: yield from _iter_leaves(c)

def _max_depth(nd):
    if nd.is_leaf(): return 0.0
    return max(c.length + _max_depth(c) for c in nd.children)

# ── États as-is (pas d'inférence) ─────────────────────────────────────────────
SYMBOL = {
    "ENSG00000123636": "BAZ2B", "ENSG00000136717": "BIN1", "ENSG00000006283": "CACNA1G",
    "ENSG00000102543": "CDADC1", "ENSG00000085733": "CTTN", "ENSG00000118922": "KLF12",
    "ENSG00000093167": "LRRFIP2", "ENSG00000011566": "MAP4K3", "ENSG00000167306": "MYO5B",
    "ENSG00000139910": "NOVA1", "ENSG00000110841": "PPFIBP1", "ENSG00000107957": "SH3PXD2A",
    "ENSG00000175387": "SMAD2",
}

def _state_from_presence(p):
    p = (p or "").upper()
    if p in ("PRESENCE", "CAN"): return "CAN"
    if p == "BOTH":              return "BOTH"
    return "ALT"

def load_leaf_states(phylo_dir):
    """species_to_ott.csv : Species -> état (PRESENCE/ABSENCE/BOTH), BOTH inclus."""
    m, path = {}, os.path.join(phylo_dir, "species_to_ott.csv")
    if os.path.isfile(path):
        with open(path) as f:
            for row in csv.DictReader(f, delimiter="\t"):
                sp = (row.get("Species") or "").strip()
                if sp: m[sp] = _state_from_presence(row.get("Presence"))
    return m

def assign_states_asis(root, leaf_state=None):
    """États tels quels : feuilles via species_to_ott (3 états dont BOTH),
    nœuds internes via l'annotation Presence de l'arbre (binaire)."""
    leaf_state = leaf_state or {}
    def _a(nd):
        if nd.is_leaf() and nd.name in leaf_state:
            nd.ml_state = leaf_state[nd.name]
        else:
            nd.ml_state = _state_from_presence(nd.presence)
        nd.ml_confidence = None
        for c in nd.children:
            _a(c)
    _a(root)

# ── Main ──────────────────────────────────────────────────────────────────────
def read_emergence(phylo_dir):
    clade = date = derived = None
    path = os.path.join(phylo_dir, "dating.txt")
    if os.path.isfile(path):
        for line in open(path):
            # cassette
            if line.startswith("Clade emergence:"): clade = line.split(":", 1)[1].strip()
            elif line.startswith("Date emergence:"): date = line.split(":", 1)[1].strip()
            # MEX
            elif line.startswith("Emergence clade:"): clade = line.split(":", 1)[1].strip()
            elif line.startswith("Emergence age:"): date = line.split(":", 1)[1].strip()
            elif line.startswith("Derived exon:"):
                d = line.split(":", 1)[1].strip()
                if d and not d.lower().startswith("none"): derived = d
    return clade, date, derived

def find_named(root, name):
    if name and root.name == name: return root
    for c in root.children:
        r = find_named(c, name)
        if r is not None: return r
    return None

def render_schema_svg(nwk_path, out_dir, label="", event_id="",
                      svg_name="tree_schema.svg", svg_named_name="tree_schema_named.svg",
                      log_scale=True, same_length=True, labels=None):
    """Génère le SCHÉMA simplifié (SVG) depuis un tree.nwk + species_to_ott.csv +
    dating.txt situés dans le dossier de nwk_path, et l'écrit dans out_dir sous
    <svg_name> / <svg_named_name>. Mode 'asis' (réutilise les états, pas de pastml).
    Par défaut : échelle LOG des Ma (log_scale) + feuilles alignées (same_length).
    Retourne True si un schéma a été produit (au moins une TARGET_CLASS), sinon False.
    Point d'entrée utilisé par le pipeline (reorganize_outputs) ; main() reste inchangé.
    """
    global SAME_LENGTH, LOG_SCALE, LABELS
    SAME_LENGTH = same_length
    LOG_SCALE = log_scale
    if labels:
        LABELS = labels
    src_dir = os.path.dirname(os.path.abspath(nwk_path))
    os.makedirs(out_dir, exist_ok=True)
    full_root = parse_nhx(open(nwk_path).read())
    root_mya = _max_depth(full_root)
    leaf_state = load_leaf_states(src_dir)
    assign_states_asis(full_root, leaf_state)
    emg_clade, emg_date, emg_derived = read_emergence(src_dir)
    vis_root = prune_for_vis(copy.deepcopy(full_root))
    if vis_root is None:
        return False
    vis_root = collapse_singles(vis_root, keep=emg_clade)
    emg_node = find_named(vis_root, emg_clade) if emg_clade else None
    if emg_node is None:
        emg_node = vis_root
    emg_node.ml_state = "CAN"
    for named, fname in [(False, svg_name), (True, svg_named_name)]:
        with open(os.path.join(out_dir, fname), "w") as f:
            f.write(make_svg(vis_root, label or "", root_mya, event_id, named, emg_clade, emg_date, emg_derived))
    return True


def main():
    global LABELS
    # Batch standalone : SIMPLE_TREE_MODE=m -> legende MEX (CAN/ALT/BOTH).
    if os.environ.get("SIMPLE_TREE_MODE", "").lower() == "m":
        LABELS = LABELS_MEX
    os.makedirs(OUT_ROOT, exist_ok=True)
    gene_dirs = sorted(d for d in os.listdir(BASE_DIR)
                       if d.startswith("ENSG") and os.path.isdir(os.path.join(BASE_DIR, d)))

    for gene_id in gene_dirs:
        nwk_files = sorted(glob.glob(
            os.path.join(BASE_DIR, gene_id, "Shire", "*", "phylogeny", "tree.nwk")))
        if not nwk_files:
            print(f"[skip] {gene_id}: no tree.nwk"); continue

        nwk_path = nwk_files[0]
        event_id = os.path.basename(os.path.dirname(os.path.dirname(nwk_path)))
        print(f"Processing {gene_id} (event {event_id}) ...", flush=True)

        # ── 1. Lire l'arbre complet ───────────────────────────────────────────
        full_root = parse_nhx(open(nwk_path).read())
        n_full = sum(1 for _ in _iter_leaves(full_root))
        root_mya = _max_depth(full_root)
        print(f"  arbre complet : {n_full} feuilles  root≈{root_mya:.0f} Ma", flush=True)

        _sym    = SYMBOL.get(gene_id, "")
        _label  = f"{gene_id}_{_sym}" if _sym else gene_id
        out_dir = os.path.join(OUT_ROOT, _label)
        pastml_dir = os.path.join(out_dir, "pastML")
        os.makedirs(out_dir, exist_ok=True)

        # ── 2. États tels quels : feuilles (BOTH inclus) via species_to_ott ──
        leaf_state = load_leaf_states(os.path.dirname(nwk_path))
        assign_states_asis(full_root, leaf_state)
        emg_clade, emg_date, emg_derived = read_emergence(os.path.dirname(nwk_path))

        # ── 3. Sauvegarder l'arbre complet annoté ────────────────────────────
        with open(os.path.join(out_dir, "full_tree.nwk"), "w") as f:
            f.write(to_nhx_pastml(full_root) + ";\n")

        # ── 4. Tronquer pour la visualisation ────────────────────────────────
        vis_root = copy.deepcopy(full_root)
        vis_root = prune_for_vis(vis_root)
        if vis_root is None:
            print(f"  [SKIP] aucune TARGET_CLASS trouvée"); continue
        vis_root = collapse_singles(vis_root, keep=emg_clade)
        # émergence (dating.txt) : forcer la présence à l'apparition (rose -> bleu)
        emg_node = find_named(vis_root, emg_clade) if emg_clade else None
        if emg_node is None: emg_node = vis_root
        emg_node.ml_state = "CAN"
        n_vis = len(get_leaves(vis_root))
        print(f"  arbre tronqué : {n_vis} feuilles (TARGET_CLASSES)", flush=True)

        # ── 5. Newick tronqué ────────────────────────────────────────────────
        with open(os.path.join(out_dir, "simple_tree.nwk"), "w") as f:
            f.write(to_newick(vis_root) + ";\n")

        # ── 6. SVG ───────────────────────────────────────────────────────────
        for named, fname in [(False, "simple_tree.svg"), (True, "simple_tree_named.svg")]:
            with open(os.path.join(out_dir, fname), "w") as f:
                f.write(make_svg(vis_root, _label, root_mya, event_id, named, emg_clade, emg_date, emg_derived))

        # ── 7. Copier dating.txt ──────────────────────────────────────────────
        dating_src = os.path.join(os.path.dirname(nwk_path), "dating.txt")
        if os.path.isfile(dating_src):
            shutil.copy2(dating_src, os.path.join(out_dir, "dating.txt"))

        print(f"  → {out_dir}/\n", flush=True)

if __name__ == "__main__":
    main()
