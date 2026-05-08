# Nucleotide Sequence Analysis Tool

A web-based bioinformatics application for analyzing DNA and RNA nucleotide sequences. Detect sequence types, perform transcription and translation, and find complementary strands.

**Course:** CSC 442 - Bioinformatics  
**Institution:** Covenant University

---

## 🧬 Features

### DNA Analysis
- **Transcription**: Convert DNA template strand to mRNA (T → U)
- **Translation**: Translate mRNA to amino acid sequences (3-letter and 1-letter codes)
- **tRNA Generation**: Derive anticodon tRNA strand from mRNA

### RNA Analysis
- **Complement Strand**: Generate complementary RNA strand (A↔U, G↔C)
- **Reverse Complement**: Calculate reverse complement of RNA sequences

### User Interface
- Clean, modern dark theme with color-coded nucleotides
- Real-time sequence type detection
- Copy-to-clipboard functionality for all results
- Mobile-responsive design
- Loading indicators and error handling

---

## 🚀 Quick Start

### Prerequisites
- Python 3.8+
- pip (Python package manager)

### Installation

1. **Clone the repository:**
   ```bash
   git clone https://github.com/yourusername/nucleotide-sequence-analysis.git
   cd nucleotide-sequence-analysis
   ```

2. **Create a virtual environment:**
   ```bash
   python -m venv venv
   source venv/bin/activate  # On Windows: venv\Scripts\activate
   ```

3. **Install dependencies:**
   ```bash
   pip install -r requirements.txt
   ```

### Running Locally

```bash
python app.py
```

The application will start at `http://localhost:5000`

---

## 📦 API Endpoints

### Analyze Sequence
**POST** `/api/analyze`

Request body:
```json
{
  "sequence": "ATGAAACCCGGGTTTTAA"
}
```

Response (DNA):
```json
{
  "success": true,
  "type": "DNA",
  "input": "ATGAAACCCGGGTTTTAA",
  "mrna": "AUGAAACCCGGGUUUUAA",
  "trna": "UACUUUGGGCCCAAAAU",
  "amino_acids_3": [
    {"three": "Met", "one": "M"},
    {"three": "Lys", "one": "K"}
  ],
  "amino_acids_1": "MK",
  "complement": null,
  "reverse_complement": null
}
```

Response (RNA):
```json
{
  "success": true,
  "type": "RNA",
  "input": "AUGAAACCCGGGUUUUAA",
  "mrna": null,
  "trna": null,
  "amino_acids_3": [],
  "amino_acids_1": "",
  "complement": "UACUUUGGGCCCAAAAU",
  "reverse_complement": "UAAAGUGGGGCUUUGUA"
}
```

Error response:
```json
{
  "success": false,
  "error": "Invalid nucleotide character(s) found: X, Y"
}
```

### Health Check
**GET** `/api/health`

Response:
```json
{
  "status": "healthy",
  "service": "Nucleotide Sequence Analysis"
}
```

---

## 🌐 Deployment on Render

### Setup

1. **Push to GitHub:**
   ```bash
   git add .
   git commit -m "Initial commit"
   git push origin main
   ```

2. **Create Render Account:**
   - Go to [render.com](https://render.com)
   - Sign up and connect your GitHub account

3. **Create New Web Service:**
   - Click "New +" → "Web Service"
   - Connect your GitHub repository
   - Choose the repository

4. **Configure:**
   - **Name**: `nucleotide-sequence-analysis` (or your preferred name)
   - **Environment**: Python 3
   - **Build Command**: `pip install -r requirements.txt`
   - **Start Command**: `gunicorn app:app`
   - **Instance Type**: Free (or paid for better performance)

5. **Deploy:**
   - Click "Create Web Service"
   - Render will automatically deploy when you push to main

---

## 🗂️ Project Structure

```
nucleotide-sequence-analysis/
├── app.py                      # Flask application and API endpoints
├── requirements.txt            # Python dependencies
├── Procfile                    # Render deployment configuration
├── .gitignore                  # Git ignore file
├── README.md                   # This file
├── nucleotide_analysis.py      # Original analysis module (reference)
└── templates/
    └── index.html             # Frontend UI and logic
```

---

## 🔧 Configuration

### Environment Variables

For production, set these environment variables on Render:

- `FLASK_ENV=production` (default)
- `PORT=10000` (Render's default, handled automatically)

---

## 📊 Accepted Inputs

### DNA Sequences
Valid bases: **A**, **T**, **G**, **C**

Example: `ATGAAACCCGGGTTTTAA`

### RNA Sequences
Valid bases: **A**, **U**, **G**, **C**

Example: `AUGAAACCCGGGUUUUAA`

Spaces and case are automatically normalized.

---

## 🧪 Testing

Test the API locally:

```bash
# Test DNA sequence
curl -X POST http://localhost:5000/api/analyze \
  -H "Content-Type: application/json" \
  -d '{"sequence": "ATGAAACCCGGGTTTTAA"}'

# Test RNA sequence
curl -X POST http://localhost:5000/api/analyze \
  -H "Content-Type: application/json" \
  -d '{"sequence": "AUGAAACCCGGGUUUUAA"}'

# Health check
curl http://localhost:5000/api/health
```

---

## 🎨 Customization

### Styling
Edit `templates/index.html` - CSS variables are at the top:
- Colors: `--accent`, `--green`, `--purple`, etc.
- Base colors: `--A`, `--T`, `--G`, `--C`, `--U`

### Backend Logic
Modify `app.py`:
- `CODON_TABLE`: Add or modify codon translations
- `translate_mrna()`: Adjust translation rules
- API endpoints: Add new analysis features

---

## 📝 License

This project is part of CSC 442 coursework at Covenant University.

---

## 👤 Author

Created for Covenant University CSC 442 - Bioinformatics Course

---

## 🤝 Contributing

Contributions are welcome! Feel free to submit pull requests.

---

## 📞 Support

For issues or questions, please open an issue on GitHub or contact the course instructor.

---

## 📚 References

- NCBI Genetic Code Table: https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi
- Codon Usage Database: https://www.kazusa.or.jp/codon/
- Render Documentation: https://render.com/docs

---

**Happy Analyzing! 🧬**
