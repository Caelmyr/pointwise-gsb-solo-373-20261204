FROM python@sha256:da047cb8f9d1d98e5c070f5300ba9f7274e33b8fc0e5be5ed88740aed1b95ba9
WORKDIR /opt/maskdose
ENV PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MASKDOSE_HOST=0.0.0.0 PORT=8080 MASKDOSE_DATA=/var/lib/maskdose
COPY requirements.lock ./
COPY .wheelhouse /opt/wheels
RUN python -m pip install --no-index --find-links=/opt/wheels -r requirements.lock && python -m pip check
COPY maskdose ./maskdose
COPY image_lab ./image_lab
COPY templates ./templates
COPY static ./static
RUN useradd --system --uid 10373 --home-dir /var/lib/maskdose maskdose && install -d -o maskdose -g maskdose /var/lib/maskdose
USER maskdose
EXPOSE 8080
HEALTHCHECK --interval=4s --timeout=3s --start-period=12s CMD ["python", "-c", "import urllib.request; urllib.request.urlopen('http://127.0.0.1:8080/health', timeout=2)"]
CMD ["python", "-m", "maskdose.web"]
