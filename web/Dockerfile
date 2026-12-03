# miRPV-NG v1.1 web interface (sequence-only mode)
FROM python:3.11-slim

# RNAfold binary (ViennaRNA) from Debian; Python deps pinned to the versions the models were trained with
RUN apt-get update && apt-get install -y --no-install-recommends vienna-rna curl \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /app
COPY requirements.txt ./
RUN pip install --no-cache-dir -r requirements.txt

COPY app.py ./
COPY mirpv_ng/ mirpv_ng/
COPY models/ models/
COPY templates/ templates/
RUN mkdir -p results uploads

ENV PORT=8080 PYTHONUNBUFFERED=1 OMP_NUM_THREADS=2
EXPOSE 8080
CMD ["sh", "-c", "gunicorn app:app --bind 0.0.0.0:${PORT} --workers 1 --threads 8 --timeout 600"]
