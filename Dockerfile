# patentgen (BioSborka) — образ с Python 3.12, RDKit и Java (для OPSIN: название -> структура)
FROM python:3.12-slim-bookworm

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1 \
    PIP_DISABLE_PIP_VERSION_CHECK=1

# Java нужна py2opsin (OPSIN: химическое название -> структура). Берём готовую JRE из официального образа
# Eclipse Temurin, чтобы не зависеть от apt-репозиториев.
COPY --from=eclipse-temurin:17-jre /opt/java/openjdk /opt/java/openjdk
ENV JAVA_HOME=/opt/java/openjdk \
    PATH=/opt/java/openjdk/bin:$PATH

WORKDIR /app

# Сначала только зависимости, чтобы слой кэшировался при правках кода
COPY pyproject.toml README.md ./
COPY src/patentgen/__init__.py src/patentgen/__init__.py
# Необязательный корпоративный CA (docker build --secret id=ca,src=ca.crt): нужен только за прокси с подменой TLS
# gcc + python3-dev нужны для сборки C-расширения molbloom; после pip install удаляем их, чтобы не тащить в образ
RUN --mount=type=secret,id=ca,required=false \
    if [ -s /run/secrets/ca ]; then export PIP_CERT=/run/secrets/ca; fi \
 && apt-get update \
 && apt-get install -y --no-install-recommends gcc python3-dev \
 && pip install ".[dev,opsin]" && pip uninstall -y patentgen \
 && apt-get purge -y --auto-remove gcc python3-dev \
 && rm -rf /var/lib/apt/lists/*

# Код, тесты, данные и обёртка
COPY src ./src
COPY tools ./tools
COPY tests ./tests
COPY data ./data
COPY docs ./docs
COPY docker ./docker
RUN pip install --no-deps -e . \
 && useradd -m -u 1000 app \
 && mkdir -p /work/out /work/.cache && chown -R app:app /work /app && chmod 777 /work/out /work/.cache

USER app
ENV PATENTGEN_CACHE=/work/.cache \
    MPLCONFIGDIR=/tmp/matplotlib \
    HOME=/tmp \
    STREAMLIT_SERVER_HEADLESS=true \
    STREAMLIT_SERVER_ADDRESS=0.0.0.0 \
    STREAMLIT_SERVER_PORT=8501 \
    STREAMLIT_SERVER_FILE_WATCHER_TYPE=none \
    STREAMLIT_SERVER_MAX_UPLOAD_SIZE=200 \
    STREAMLIT_BROWSER_GATHER_USAGE_STATS=false \
    STREAMLIT_CLIENT_TOOLBAR_MODE=minimal \
    STREAMLIT_THEME_PRIMARY_COLOR="#2563eb"
WORKDIR /work

# Порт веб-интерфейса (сервис web в docker-compose.yml)
EXPOSE 8501

ENTRYPOINT ["python", "/app/docker/pipeline.py"]
CMD ["/app/data/set01_wo2023083285/clean/inputs", "--out", "/work/out"]