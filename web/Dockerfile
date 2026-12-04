# miRPV-NG v1.1 web interface (sequence-only mode)
# ViennaRNA comes from bioconda (same RNAfold 2.7.0 the models were built with).
FROM mambaorg/micromamba:1.5.10
USER root
WORKDIR /app
RUN micromamba install -y -n base -c conda-forge -c bioconda \
        python=3.11 viennarna=2.7.0 numpy=1.26.4 scipy=1.13.1 pandas=2.2.3 scikit-learn=1.7.2 \
        xgboost=2.1.4 biopython=1.84 matplotlib=3.9.2 joblib flask=3.0 gunicorn reportlab \
    && micromamba clean -a -y
ENV PATH=/opt/conda/bin:$PATH PORT=8080 PYTHONUNBUFFERED=1 OMP_NUM_THREADS=2

COPY app.py ./
COPY mirpv_ng/ mirpv_ng/
COPY models/ models/
COPY templates/ templates/
COPY examples.json ./
RUN mkdir -p results uploads && RNAfold --version

EXPOSE 8080
CMD ["sh", "-c", "gunicorn app:app --bind 0.0.0.0:${PORT} --workers 1 --threads 8 --timeout 600"]
