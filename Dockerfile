# GFViewer web portal -- container image for NRP Nautilus (or any Kubernetes / Docker host).
#
#   docker build -t gfviewer .
#   docker run --rm -p 8080:8080 -e SECRET_KEY=change-me gfviewer
#
# Runs as a non-root user on port 8080. Job files and usage counters go to /data
# (mount a volume there to keep them across restarts; otherwise they live only
# as long as the pod).
FROM python:3.12-slim-bookworm

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1 \
    PIP_DISABLE_PIP_VERSION_CHECK=1 \
    MPLBACKEND=Agg \
    MPLCONFIGDIR=/tmp/matplotlib \
    PORT=8080 \
    GFVIEWER_DATA_DIR=/data/jobs \
    GFVIEWER_USAGE_FILE=/data/usage.json

WORKDIR /app

# Runtime + web dependencies only (pytest is a dev dependency and stays out).
COPY requirements.txt .
RUN grep -v -i '^pytest' requirements.txt > /tmp/req.txt \
 && pip install -r /tmp/req.txt \
 && rm /tmp/req.txt

# The app serves templates/ and static/ relative to the source tree, so the
# checkout is copied as-is rather than pip-installed as a wheel.
COPY gfviewer/ gfviewer/
COPY gfviewer_web/ gfviewer_web/
COPY templates/ templates/
COPY static/ static/
COPY docs/ docs/
COPY flaskapp.py gfviewer.py pyproject.toml README.md LICENSE ./

RUN useradd --uid 1000 --create-home gfviewer \
 && mkdir -p /data/jobs /tmp/matplotlib \
 && chown -R gfviewer:gfviewer /data /tmp/matplotlib
USER 1000

EXPOSE 8080
VOLUME ["/data"]

HEALTHCHECK --interval=30s --timeout=5s --start-period=20s --retries=3 \
  CMD python -c "import urllib.request,os; urllib.request.urlopen('http://127.0.0.1:%s/api/health' % os.environ.get('PORT','8080'), timeout=4)"

# One worker + threads: the job registry is in memory, so more processes would
# not see each other's jobs. Scale with GFVIEWER_WORKERS (render threads) and
# GUNICORN_THREADS, not with extra gunicorn workers.
CMD ["sh", "-c", "exec gunicorn --workers 1 --threads ${GUNICORN_THREADS:-4} --timeout ${GUNICORN_TIMEOUT:-180} --bind 0.0.0.0:${PORT} --access-logfile - 'gfviewer_web:create_app()'"]
