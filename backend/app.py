from flask import Flask, request, jsonify
from flask_cors import CORS
from analysis import analyze_sequence

app = Flask(__name__)
CORS(app, resources={r"/api/*": {"origins": "*"}})

EXAMPLE_SEQUENCE = (
    "AATTTTTTTTTTTGACAAATTTTTTTTTTTTTTTTTTATAATAGCTTG"
    "AGGAGGTTTTTTTTATGAAAGCAATTTTCGTACTGAAAGGTTTTGTT"
    "GCAGGTCAGCGTAATGCAACGCGTGCGGCAATGCAAGCATTTGCACGT"
    "GCACGTAAAGCGGCAAAGCGCTTTTGCGCTTTGCCTTTTTTTTTTT"
)

@app.route("/health", methods=["GET"])
def health_check():
    return jsonify({"status": "ok", "message": "DNA Analyzer API is running"})

@app.route("/api/example", methods=["GET"])
def get_example():
    return jsonify({
        "sequence": EXAMPLE_SEQUENCE,
        "description": (
            "Séquence synthétique contenant : un promoteur bactérien "
            "(Box -35 + Box -10), une séquence Shine-Dalgarno, un ORF, "
            "un codon stop et un terminateur rho-indépendant."
        )
    })

@app.route("/api/analyze", methods=["POST"])
def analyze():
    data = request.get_json(silent=True)
    if not data or "sequence" not in data:
        return jsonify({"error": "Le champ 'sequence' est requis dans le corps JSON."}), 400
    result = analyze_sequence(data["sequence"])
    if "error" in result:
        return jsonify(result), 422
    return jsonify(result), 200

if __name__ == "__main__":
    print("🧬 DNA Analyzer API — http://localhost:5000")
    app.run(debug=True, host="0.0.0.0", port=5000)
