// Analyse bayésienne : poids (courbes OMS), tétées, couches.
// Fonctions pures, utilisables dans l'appli (navigateur) et sous node.
(function (root) {
'use strict';
const DAY = 86400e3;
const Z90 = 1.6449;

// OMS, Child Growth Standards, poids pour l'âge, FILLES : paramètres LMS.
// Semaines 0 à 13 (table « Birth to 13 weeks »), puis mois 4 à 24 (table « Birth to 5 years »).
// Âge en jours : semaine × 7, mois × 30,4375.
const WHO_GIRLS = [
  [0, 0.3809, 3.2322, 0.14171], [7, 0.2671, 3.3388, 0.14600], [14, 0.2304, 3.5693, 0.14339], [21, 0.2024, 3.8352, 0.14060],
  [28, 0.1789, 4.0987, 0.13805], [35, 0.1582, 4.3476, 0.13583], [42, 0.1395, 4.5793, 0.13392], [49, 0.1224, 4.7950, 0.13228],
  [56, 0.1065, 4.9959, 0.13087], [63, 0.0918, 5.1842, 0.12966], [70, 0.0779, 5.3618, 0.12861], [77, 0.0648, 5.5295, 0.12770],
  [84, 0.0525, 5.6883, 0.12691], [91, 0.0407, 5.8393, 0.12622],
  ...[[4, -0.0050, 6.4237, 0.12402], [5, -0.0430, 6.8985, 0.12274], [6, -0.0756, 7.2970, 0.12204], [7, -0.1039, 7.6422, 0.12178],
    [8, -0.1288, 7.9487, 0.12181], [9, -0.1507, 8.2254, 0.12199], [10, -0.1700, 8.4800, 0.12223], [11, -0.1872, 8.7192, 0.12247],
    [12, -0.2024, 8.9481, 0.12268], [13, -0.2158, 9.1699, 0.12283], [14, -0.2278, 9.3870, 0.12294], [15, -0.2384, 9.6008, 0.12299],
    [16, -0.2478, 9.8124, 0.12303], [17, -0.2562, 10.0226, 0.12306], [18, -0.2637, 10.2315, 0.12309], [19, -0.2703, 10.4393, 0.12315],
    [20, -0.2762, 10.6464, 0.12323], [21, -0.2815, 10.8534, 0.12335], [22, -0.2862, 11.0608, 0.12350], [23, -0.2903, 11.2688, 0.12369],
    [24, -0.2941, 11.4775, 0.12390]].map(([m, L, M, S]) => [m * 30.4375, L, M, S]),
];
const WHO_MAX_DAYS = WHO_GIRLS[WHO_GIRLS.length - 1][0];

function lms(ageDays) {
  const a = Math.min(WHO_MAX_DAYS, Math.max(0, ageDays));
  let i = 0; while (i < WHO_GIRLS.length - 2 && WHO_GIRLS[i + 1][0] < a) i++;
  const [d0, L0, M0, S0] = WHO_GIRLS[i], [d1, L1, M1, S1] = WHO_GIRLS[i + 1], f = (a - d0) / (d1 - d0);
  return {L: L0 + f * (L1 - L0), M: 1000 * (M0 + f * (M1 - M0)), S: S0 + f * (S1 - S0)};
}
// Poids (g) au z donné, et z d'un poids (g) — formules LMS de l'OMS.
function whoWeight(ageDays, z) { const {L, M, S} = lms(ageDays); return M * Math.pow(1 + L * S * z, 1 / L); }
function whoZ(ageDays, g) { const {L, M, S} = lms(ageDays); return (Math.pow(g / M, L) - 1) / (L * S); }

function normCdf(x) { // Abramowitz-Stegun 7.1.26
  const t = 1 / (1 + 0.3275911 * Math.abs(x) / Math.SQRT2);
  const y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x / 2);
  return x >= 0 ? (1 + y) / 2 : (1 - y) / 2;
}
function solve(A, b) { // élimination de Gauss, petits systèmes ; b vecteur ou matrice
  const n = A.length, M = A.map((r, i) => [...r, ...(Array.isArray(b[0]) ? b[i] : [b[i]])]), m = M[0].length;
  for (let c = 0; c < n; c++) {
    let p = c; for (let r = c + 1; r < n; r++) if (Math.abs(M[r][c]) > Math.abs(M[p][c])) p = r;
    [M[c], M[p]] = [M[p], M[c]];
    for (let r = 0; r < n; r++) if (r !== c) { const k = M[r][c] / M[c][c]; for (let j = c; j < m; j++) M[r][j] -= k * M[c][j]; }
  }
  return M.map((r, i) => r.slice(n).map(v => v / M[i][i]));
}

/*
 * Poids, à partir du 4e jour (avant : perte de poids physiologique, non modélisée).
 *   poids_i = a + v * (t_i - maintenant) + biais_balance(i) + bruit_i
 *   bruit_i ~ N(0, sigmaMesure²)   couche, vêtements, avant/après tétée (50 ml bus = 50 g)
 *   pesée saisie avec « ± err » (bornes à 90 %) : bruit_i réglé pour que l'écart total, biais compris, vaille err
 *   biais_b ~ N(0, sigmaBalance²)  commun à toutes les pesées d'une même balance
 * A priori : v ~ N(vitesse OMS dans le couloir de naissance, sigmaV²) ; a ~ N(poids de ce couloir, 300²).
 * Postérieur gaussien exact.
 */
function weightModel(o) {
  const P = Object.assign({sigmaMesure: 35, sigmaBalance: 30, sigmaV: 10, joursPerte: 4}, o);
  const age = t => (t - P.naissance) / DAY;
  const zNaiss = whoZ(0, P.poidsNaissance);
  const tRef = P.maintenant, aNow = age(tRef);
  const vRef = (whoWeight(aNow + 3.5, zNaiss) - whoWeight(aNow - 3.5, zNaiss)) / 7;
  const aRef = whoWeight(aNow, zNaiss);
  // écart type du bruit d'une pesée (hors biais de balance)
  const bruit = p => p.err > 0 ? Math.sqrt(Math.max((p.err / Z90) ** 2 - P.sigmaBalance ** 2, 10 ** 2)) : P.sigmaMesure;
  const all = P.pesees.slice().sort((a, b) => a.t - b.t).map(p => ({...p, jour: age(p.t), z: whoZ(age(p.t), p.g), sigma: Math.hypot(bruit(p), P.sigmaBalance)}));
  const pts = all.filter(p => p.jour >= P.joursPerte);
  const res = {zNaiss, ageMaintenant: aNow, vRef, n: pts.length, pesees: all, sigmaPesee: Math.hypot(P.sigmaMesure, P.sigmaBalance)};
  if (!pts.length) return res;
  const n = pts.length;
  const S = pts.map((p, i) => pts.map((q, j) => (i === j ? bruit(p) ** 2 : 0) + ((i === j || (p.balance && p.balance === q.balance)) ? P.sigmaBalance ** 2 : 0)));
  const X = pts.map(p => [1, (p.t - tRef) / DAY]), y = pts.map(p => p.g);
  const SiX = solve(S, X), Siy = solve(S, y).map(r => r[0]);
  const XtSiX = [[0, 0], [0, 0]], XtSiy = [0, 0];
  for (let i = 0; i < n; i++) for (let a = 0; a < 2; a++) { XtSiy[a] += X[i][a] * Siy[i]; for (let b = 0; b < 2; b++) XtSiX[a][b] += X[i][a] * SiX[i][b]; }
  const post = (prA, prV) => {
    const Pa = 1 / prA[1] ** 2, Pv = 1 / prV[1] ** 2;
    const A = [[XtSiX[0][0] + Pa, XtSiX[0][1]], [XtSiX[1][0], XtSiX[1][1] + Pv]];
    const m = solve(A, [XtSiy[0] + Pa * prA[0], XtSiy[1] + Pv * prV[0]]).map(r => r[0]);
    const C = solve(A, [[1, 0], [0, 1]]);
    return {a: m[0], v: m[1], sa: Math.sqrt(C[0][0]), sv: Math.sqrt(C[1][1]), cov: C[0][1]};
  };
  const q = post([aRef, 300], [vRef, P.sigmaV]);
  res.vitesse = {moy: q.v, et: q.sv, ic90: [q.v - Z90 * q.sv, q.v + Z90 * q.sv], pSous20: normCdf((20 - q.v) / q.sv), pSousRef: normCdf((vRef - q.v) / q.sv)};
  res.poidsMaintenant = {moy: q.a, et: q.sa, ic90: [q.a - Z90 * q.sa, q.a + Z90 * q.sa], z: whoZ(aNow, q.a)};
  if (n >= 2) { const d = post([aRef, 1e5], [vRef, 1e5]); res.vitesseDonneesSeules = {moy: d.v, et: d.sv}; }
  res.trajectoire = [];
  for (let t = pts[0].t; t <= tRef + 1; t += DAY / 4) {
    const dt = (t - tRef) / DAY, m = q.a + q.v * dt, s = Math.sqrt(q.sa ** 2 + dt * dt * q.sv ** 2 + 2 * dt * q.cov);
    res.trajectoire.push({t, jour: age(t), moy: m, bas: m - Z90 * s, haut: m + Z90 * s});
  }
  return res;
}

// Quantiles / répartition Gamma (Wilson-Hilferty) et Beta (approximation normale par moments).
function gammaQ(k, r, z) { const c = 1 / (9 * k); return k / r * Math.pow(1 - c + z * Math.sqrt(c), 3); }
function gammaCdf(x, k, r) { const c = 1 / (9 * k); return normCdf((Math.cbrt(x * r / k) - (1 - c)) / Math.sqrt(c)); }

/*
 * Tétées. Le nombre est bien connu (95 % des tétées notées) ; la durée de succion effective ne l'est pas
 * (le bébé reste au sein sans téter, s'endort...).
 *   Une tétée = passages au sein séparés de moins de 30 min.
 *   Nombre réel par jour = notées / pNote (pNote = 0,95), intervalle [notées ; notées + oubli probable].
 *   Succion effective = durée chronométrée × f, f ~ Beta(7, 3) : en moyenne 70 %, 90 % entre 45 % et 90 %.
 *   f est commun à la journée (c'est une habitude, pas un bruit qui se moyenne d'une tétée à l'autre).
 *   Durées > 60 min : chrono oublié, remplacées par la durée médiane.
 * Norme sur le nombre : au moins 8 par 24 h (UNICEF UK, AAP). Pas de norme sur la durée.
 */
function poisQ(mu, p) { let k = 0, c = Math.exp(-mu), t = c; while (c < p && k < 200) { k++; t *= mu / k; c += t; } return k; }
function sessions(entries, gapMin = 30) {
  const f = entries.filter(e => e.type === 'tetee').sort((a, b) => a.t - b.t), S = [];
  for (const e of f) {
    const L = S[S.length - 1], fin = e.t + (e.dur || 0) * 1000;
    if (L && e.t - L.fin < gapMin * 60e3) { L.parts.push(e); L.fin = Math.max(L.fin, fin); }
    else S.push({t: e.t, fin, parts: [e]});
  }
  return S;
}
function feedsModel(entries, o) {
  const P = Object.assign({pNote: 0.95, fa: 7, fb: 3, dureeMax: 60, k0: 4, r0: 0.4}, o);
  const fm = P.fa / (P.fa + P.fb), fs = Math.sqrt(P.fa * P.fb / ((P.fa + P.fb) ** 2 * (P.fa + P.fb + 1)));
  const fLo = Math.max(0.05, fm - Z90 * fs), fHi = Math.min(1, fm + Z90 * fs);
  const tetees = entries.filter(e => e.type === 'tetee');
  const ok = tetees.map(e => e.dur).filter(d => d != null && d / 60 <= P.dureeMax).sort((a, b) => a - b);
  const medianEntry = ok.length ? ok[ok.length >> 1] : 0;
  const aberrantes = tetees.filter(e => e.dur != null && e.dur / 60 > P.dureeMax);
  const S = sessions(entries);
  const jours = dailyWindows(P.debut, P.maintenant).map(J => {
    const ses = S.filter(s => s.t >= J.de && s.t < J.a), n = ses.length, exp = (J.a - J.de) / DAY;
    const chrono = ses.reduce((a, s) => a + s.parts.reduce((b, p) => b + (p.dur == null || p.dur / 60 > P.dureeMax ? medianEntry : p.dur), 0), 0) / 60;
    const oubli = 1 / P.pNote; // tétées oubliées : même durée moyenne
    return {jour: J.jour, de: J.de, exposition: exp, complet: exp > 0.99, notees: n, moy: n / P.pNote, bas: n, haut: n + poisQ(n * (1 - P.pNote) / P.pNote, 0.95),
      chronoMin: chrono, succionMin: chrono * oubli * fm, succionBas: chrono * fLo, succionHaut: chrono * oubli * fHi};
  });
  const comp = jours.filter(j => j.complet).slice(-3);
  let rythme = null;
  if (comp.length) {
    const n = comp.reduce((a, j) => a + j.notees, 0), k = P.k0 + n, r = P.r0 + comp.length * P.pNote;
    rythme = {jours: comp.length, notees: n, moy: k / r, bas: gammaQ(k, r, -Z90), haut: gammaQ(k, r, Z90), pSous8: gammaCdf(8, k, r)};
  }
  const sesMin = S.map(s => s.parts.reduce((a, p) => a + (p.dur || 0), 0) / 60).filter(x => x > 0 && x <= P.dureeMax).sort((a, b) => a - b);
  return {jours, rythme, fractionSuccion: {moy: fm, bas: fLo, haut: fHi}, dureeMedianeTetee: sesMin[sesMin.length >> 1], aberrantes};
}

// Fenêtres journalières (jour civil local), première et dernière partielles (gardées si > 3 h).
function dailyWindows(debut, fin) {
  const out = [], d0 = new Date(debut); d0.setHours(0, 0, 0, 0);
  for (let d = d0.getTime(); d < fin;) {
    const nx = new Date(d); nx.setDate(nx.getDate() + 1);
    const de = Math.max(d, debut), a = Math.min(nx.getTime(), fin), dd = new Date(d);
    if (a - de > 3 * 3600e3) out.push({jour: dd.getFullYear() + '-' + String(dd.getMonth() + 1).padStart(2, '0') + '-' + String(dd.getDate()).padStart(2, '0'), de, a});
    d = nx.getTime();
  }
  return out;
}

/*
 * Couches (selles). Saisie incomplète et quantité non notée : c'est normal.
 *   notées ~ Poisson(lambda * pNote * jours), pNote ~ Beta(2, 2) (inconnue : de 10 % à 90 %)
 *   lambda (selles / 24 h) ~ Gamma(4, 1) : bébé allaité de 1 à 6 semaines, typiquement 2 à 6 par jour
 * Calcul sur grille. Seuil de vigilance : moins de 2 selles par 24 h (NHS, UNICEF UK).
 * Peu de selles notées ne prouve rien ; beaucoup de selles notées prouve que c'est bon.
 */
function diaperModel(entries, o) {
  const P = Object.assign({nJours: 3, k0: 4, r0: 1, pa: 2, pb: 2, seuil: 2}, o);
  const de = P.maintenant - P.nJours * DAY;
  const c = entries.filter(e => e.type === 'couche' && e.t >= de && e.t <= P.maintenant);
  const nC = c.filter(e => e.caca).length;
  let Z = 0, sumL = 0, below = 0; const cdf = [];
  for (let li = 1; li <= 300; li++) {
    const lam = li * 0.05, prL = Math.pow(lam, P.k0 - 1) * Math.exp(-P.r0 * lam); let wl = 0;
    for (let pi = 1; pi < 50; pi++) {
      const p = pi / 50, prP = Math.pow(p, P.pa - 1) * Math.pow(1 - p, P.pb - 1), mu = lam * p * P.nJours;
      wl += prL * prP * Math.exp(nC * Math.log(mu) - mu);
    }
    Z += wl; sumL += wl * lam; if (lam < P.seuil) below += wl; cdf.push([lam, Z]);
  }
  const q = x => cdf.find(r => r[1] >= x * Z)[0];
  return {nJours: P.nJours, cacaNotes: nC, notesParJour: nC / P.nJours, moy: sumL / Z, bas: q(0.05), haut: q(0.95), pSousSeuil: below / Z};
}

/*
 * Cohérence poids / tétées / selles, sur la période couverte par les pesées.
 * Variable cachée commune : l'apport de lait (ml/j). Tirages Monte-Carlo.
 *   Bilan d'énergie (FAO/WHO/UNU 2004, ch. 3) :
 *     apport (kcal/j) = dépense totale + 6,3 kcal par g de poids pris (filles 0-3 mois, table 3.1)
 *     dépense totale  = N(62, 8) kcal/kg/j × poids   (table 3.2, filles 0-1 mois : 286 kcal/j pour 4,35 kg ;
 *                       équation allaités -152 + 92,8 kg : 58 kcal/kg/j à 4,35 kg)
 *     lait utilisable = N(0,62 ; 0,05) kcal/ml       (lait mature ~0,65-0,70 kcal/ml, absorption ~90-95 %)
 *   Succion -> débit : débit (ml/min de succion) = (apport - biberons) / minutes de succion effective.
 *   Selles : lien seulement qualitatif dans la littérature (Shrago 2006 ; AAP : au moins 3-4 selles/j si le
 *     bébé boit bien). Deux états : apport suffisant (prise >= 20 g/j) -> selles ~ Gamma(moyenne 4, ét 2) ;
 *     insuffisant -> selles ~ Gamma(moyenne 1,5, ét 1). Part des selles notées ~ Beta(2, 2).
 *     On compare le nombre de selles notées attendu (prédiction) à celui observé, et on met à jour
 *     P(apport suffisant) avec les selles.
 */
function rng(seed) { let s = seed >>> 0; return () => { s = (s + 0x6D2B79F5) >>> 0; let t = s; t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; }
function makeSampler(u) {
  const norm = () => { let a = 0; while (a === 0) a = u(); return Math.sqrt(-2 * Math.log(a)) * Math.cos(2 * Math.PI * u()); };
  const gamma = k => { // Marsaglia-Tsang
    if (k < 1) return gamma(k + 1) * Math.pow(u(), 1 / k);
    const d = k - 1 / 3, c = 1 / Math.sqrt(9 * d);
    for (;;) { let x, v; do { x = norm(); v = 1 + c * x; } while (v <= 0); v = v * v * v; const w = u(); if (w < 1 - 0.0331 * x ** 4 || Math.log(w) < 0.5 * x * x + d * (1 - v + Math.log(v))) return d * v; }
  };
  const beta = (a, b) => { const x = gamma(a); return x / (x + gamma(b)); };
  const pois = mu => { if (mu > 30) return Math.max(0, Math.round(mu + Math.sqrt(mu) * norm())); let k = 0, p = 1; const L = Math.exp(-mu); do { k++; p *= u(); } while (p > L); return k - 1; };
  return {norm, gamma, beta, pois};
}
function coherence(entries, W, F, o) {
  const P = Object.assign({n: 20000, seuil: 20, seed: 1, fa: 7, fb: 3}, o);
  if (!W.vitesse || W.n < 2) return null;
  const pts = W.pesees.filter(p => p.jour >= 4), de = pts[0].t, a = pts[pts.length - 1].t, jours = (a - de) / DAY;
  const poidsMoyen = pts.reduce((s, p) => s + p.g, 0) / pts.length / 1000;
  const fen = F.jours.filter(j => j.de >= de - DAY / 2 && j.de < a);
  const chrono = fen.reduce((s, j) => s + j.chronoMin / j.exposition, 0) / Math.max(1, fen.length);   // min/j chronométrées
  const cacas = entries.filter(e => e.type === 'couche' && e.caca && e.t >= de && e.t <= a).length;
  const biberon = entries.filter(e => e.type === 'biberon' && e.t >= de && e.t <= a).reduce((s, e) => s + (e.ml || 0), 0) / Math.max(jours, 1); // ml/j
  const S = makeSampler(rng(P.seed)), q = (arr, p) => arr[Math.floor(p * (arr.length - 1))];
  const apports = [], debits = [], predNotes = [];
  let wOk = 0, wOkObs = 0, wKoObs = 0, nOk = 0;
  const pObsGiven = ok => { // vraisemblance du nombre de selles notées, sachant l'état (Monte-Carlo interne)
    let s = 0; for (let i = 0; i < 400; i++) { const lam = ok ? S.gamma(4) : S.gamma(2.25) / 1.5, p = S.beta(2, 2), mu = lam * p * jours; s += Math.exp(cacas * Math.log(mu) - mu - lgamma(cacas + 1)); } return s / 400;
  };
  for (let i = 0; i < P.n; i++) {
    const v = W.vitesse.moy + W.vitesse.et * S.norm();
    const tee = (62 + 8 * S.norm()) * poidsMoyen, dep = (6.3 + 0.5 * S.norm()) * v, e = 0.62 + 0.05 * S.norm();
    const I = (tee + dep) / e; apports.push(I);
    const f = S.beta(P.fa, P.fb); debits.push(Math.max(0, I - biberon) / (chrono / 0.95 * f));
    const ok = v >= P.seuil; if (ok) nOk++;
    const lam = ok ? S.gamma(4) * 1 : S.gamma(2.25) / 1.5, p = S.beta(2, 2);   // Gamma(4,1): moyenne 4 ét 2 ; Gamma(2,25 ; 1,5): moyenne 1,5 ét 1
    predNotes.push(S.pois(lam * p * jours));
  }
  apports.sort((x, y) => x - y); debits.sort((x, y) => x - y);
  const hist = []; for (const k of predNotes) hist[k] = (hist[k] || 0) + 1;
  for (let k = 0; k < hist.length; k++) hist[k] = (hist[k] || 0) / P.n;
  const pPrior = nOk / P.n, lOk = pObsGiven(true), lKo = pObsGiven(false);
  const pPost = pPrior * lOk / (pPrior * lOk + (1 - pPrior) * lKo);
  let cum = 0; for (let k = 0; k <= cacas && k < hist.length; k++) cum += hist[k];
  return {periode: {de, a, jours, poidsMoyen}, chronoMinParJour: chrono, cacasNotes: cacas, biberonMlParJour: biberon,
    apport: {q05: q(apports, .05), q50: q(apports, .5), q95: q(apports, .95), parKg: q(apports, .5) / poidsMoyen},
    debit: {q05: q(debits, .05), q50: q(debits, .5), q95: q(debits, .95)},
    selles: {hist, observe: cacas, pValeurBas: cum, pApportSuffisantPoids: pPrior, pApportSuffisantAvecSelles: pPost, rapportVraisemblance: lOk / lKo}};
}
function lgamma(x) { let s = 0; for (let k = 2; k <= x - 1; k++) s += Math.log(k); return s; } // ln((x-1)!) pour x entier >= 1

const api = {WHO_GIRLS, lms, whoWeight, whoZ, weightModel, feedsModel, diaperModel, coherence, sessions, normCdf};
if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.Analyse = api;
})(this);
