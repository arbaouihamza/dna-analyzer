# 🧬 DNA Analyzer

Application web d'analyse de séquences ADN bactériennes.  
Backend Python/Flask + frontend HTML/CSS/JS — aucune dépendance côté client.

## Fonctionnalités

- **ORFs** — détection dans les 6 cadres de lecture (3 sens + 3 antisens)
- **Lecture codon par codon** — visualisation colorée des 6 cadres (ATG vert, stop orange)
- **Motifs biologiques** — promoteur bactérien (Box -35 / Box -10), terminateur rho-indépendant, Shine-Dalgarno

## Structure

```
dna-analyzer/
├── backend/
│   ├── analysis.py       # Logique d'analyse (Biopython)
│   ├── app.py            # Serveur Flask (API REST)
│   └── requirements.txt
├── frontend/
│   ├── index.html
│   ├── style.css
│   └── script.js
└── README.md
```

## Installation

### Backend

```bash
cd backend
python -m venv venv
source venv/bin/activate       # Windows : venv\Scripts\activate
pip install -r requirements.txt
python app.py
# API disponible sur http://localhost:5000
```

### Frontend

Ouvrir `frontend/index.html` dans un navigateur, ou :

```bash
cd frontend
python -m http.server 8080
# http://localhost:8080
```

## API

| Méthode | Route | Description |
|---------|-------|-------------|
| `POST` | `/api/analyze` | Analyse une séquence ADN |
| `GET` | `/api/example` | Séquence de test |
| `GET` | `/health` | Statut du serveur |

**Exemple de requête :**

```bash
curl -X POST http://localhost:5000/api/analyze \
  -H "Content-Type: application/json" \
  -d '{"sequence": "ATGAAATTTGCATAA"}'
```

## Dépendances

```
biopython >= 1.81
flask >= 3.0
flask-cors >= 4.0
```

## Licence

MIT
