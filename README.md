# Suivi tétées

Appli web d'une seule page pour noter tétées (sein G/D, durée facultative), couches (pipi/caca), poids et visites.
Aucun compte, aucun serveur : les données restent dans le navigateur du téléphone (localStorage). Export CSV.

## Mise en ligne (GitHub Pages, ~5 min)

1. github.com → **New repository** → nom `tetees`, **Public** (Pages est gratuit sur un dépôt public ; le dépôt ne contient
   que le code, jamais les données du bébé).
2. **Add file → Upload files** → glisser `index.html`, `sw.js`, `manifest.webmanifest`, `icon.svg` → **Commit**.
3. **Settings → Pages** → Source : *Deploy from a branch*, Branch : `main` / `(root)` → **Save**.
4. Après 1–2 min : `https://<votre-identifiant>.github.io/tetees/`.

## Sur le téléphone

- Ouvrir l'URL, puis **Ajouter à l'écran d'accueil** (iPhone : Safari → Partager ; Android : Chrome → ⋮).
  L'appli s'ouvre alors en plein écran, marche hors-ligne, et sur iPhone les données ne sont plus purgées par Safari.
- Exporter le CSV régulièrement (une pastille rouge sur ⋯ le rappelle après 3 jours sans export).
- Deux téléphones : chacun note de son côté ; pour fusionner, exporter le CSV de l'un et l'**importer** sur l'autre
  (les doublons sont écartés grâce à la colonne `id`).

## Format CSV

Séparateur `;`, UTF-8 avec BOM, virgule décimale (s'ouvre directement dans Excel en français).

| colonne | contenu |
|---|---|
| date, heure | heure locale du téléphone |
| horodatage_utc | ISO 8601 en UTC (référence pour l'import) |
| type | `tetee`, `couche`, `poids`, `visite` |
| sein | `G` / `D` |
| duree_min | minutes, vide si non mesurée |
| pipi, caca | `1` / `0` |
| poids_g | grammes |
| nb_personnes | visites |
| note, id | texte libre, identifiant unique |
