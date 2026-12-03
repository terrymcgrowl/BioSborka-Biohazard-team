# patentgen в Docker: руководство пользователя

`patentgen` превращает разнородные исходные файлы по химии и биологии (SDF, таблицы активности, тексты
синтезов и протоколов) в материалы для черновика международной патентной заявки. Docker-образ содержит всё
нужное для работы: Python 3.12, RDKit, Java (для OPSIN: перевод химических названий в структуры) и
зависимости для тестов. Ставить что-то ещё на компьютер не требуется.

> Состояние на 01.12.2026: готовы разбор входных файлов, реестр соединений с нумерацией, классы
> активности, формула Маркуша в трёх вариантах, формула изобретения (claims), SAR-лестница притязаний (K4)
> и отчёт «Examiner Objections» (K5). Образ выдаёт отчёт в JSON, таблицы CSV, текст claims и отчёт
> возражений в Markdown и DOCX. Полный DOCX заявки собирается в сквозном пайплайне J1 (в работе).

## 0. Веб-интерфейс одной командой

```bash
docker compose up -d
```

Откройте **http://localhost:8501**: загрузка файлов (или готовый пример), настройки, кнопка
«Сформировать заявку», результаты во вкладках и скачивание всего одним ZIP. Папка `./input` (если есть)
монтируется в контейнер и появляется в списке примеров. Порт меняется переменной `PATENTGEN_PORT`,
остановка: `docker compose down`. Ниже описан консольный режим для тех, кому он нужен.

## 1. Что нужно

- Docker 20.10+ (Docker Desktop на Windows и macOS, Docker Engine на Linux) с плагином `docker compose`.
- Около 2 ГБ места на диске под образ.
- Ключ LLM нужен только для флага `--llm`. Без него всё работает детерминированно.

## 2. Сборка образа

Из корня репозитория:

```bash
docker build -t patentgen .
# или
docker compose build
```

Первая сборка занимает 1–3 минуты (скачиваются базовые образы и колёса RDKit). Повторные сборки после
правок кода идут быстро, потому что зависимости лежат в отдельном кэшируемом слое.

**Если вы за корпоративным прокси с подменой TLS-сертификата**, передайте корневой сертификат как секрет
сборки. В образ он не попадёт:

```bash
docker build --secret id=ca,src=/путь/к/corp-ca.crt \
  --build-arg HTTPS_PROXY=$HTTPS_PROXY -t patentgen .
```

## 3. Быстрая проверка

```bash
docker run --rm patentgen
```

Без аргументов образ прогоняет встроенный набор `data/set01_wo2023083285/clean` (12 соединений из
WO2023083285) и печатает сводку:

```
[ingest] files=23 compounds=12 syntheses=18 protocols=3 results=21
[registry] compounds=12 numbered=12 links={'linked': 24} review_queue=0
[markush] core=...
Three variants of the Markush formula were built from 12 example compounds. ...
[claims] 4 claims from the medium variant -> /work/out/claims.txt
[redteam] findings={'high': 0, 'medium': 3, 'low': 0} -> /work/out/examiner_objections.md
[done] issues={...} -> /work/out/report.json
```

Прогнать тесты проекта внутри образа:

```bash
docker run --rm --entrypoint python -w /app patentgen -m pytest -q
# или
docker compose --profile test run --rm tests
```

Ожидаемый результат: `498 passed, 1 skipped` (в образе есть Java, поэтому тесты OPSIN тоже идут).

## 4. Запуск на своих данных

### 4.1. Как разложить файлы

Положите исходники в одну папку, например `./input`:

```
input/
├── structures.sdf               # структуры (одна или несколько SDF)
├── activity.csv | *.xlsx        # таблицы активности (csv, tsv, xlsx)
├── synthesis/                   # тексты синтезов: .txt, .docx, .md, .pdf
│   └── ...
└── bio_protocols/               # биологические методики: .txt, .docx, .md, .pdf
    └── ...
```

- Папки `synthesis/` (также `syntheses`, `chemistry`) и `bio_protocols/` (также `protocols`, `bio`,
  `biology`) задают тип текста. Тексты вне этих папок классифицируются по содержанию.
- Папка `gold/` никогда не читается: это эталон для проверки, а не вход.

### 4.2. Запуск через docker run

```bash
mkdir -p out
docker run --rm \
  --user "$(id -u):$(id -g)" \
  -v "$PWD/input:/work/input:ro" \
  -v "$PWD/out:/work/out" \
  patentgen /work/input --out /work/out
```

Флаг `--user` нужен, чтобы файлы в `out/` принадлежали вам, а не root. На Windows (PowerShell) его можно
опустить и писать `${PWD}` вместо `$PWD`.

### 4.3. Запуск через docker compose

```bash
mkdir -p input out          # положите файлы в input/
HOST_UID=$(id -u) HOST_GID=$(id -g) docker compose run --rm patentgen
```

Дополнительные параметры дописываются после имени сервиса. Путь к входу и `--out` тогда нужно указать явно:

```bash
docker compose run --rm patentgen /work/input --out /work/out --accept-suggestions --numbering synthesis
```

## 5. Параметры

| Параметр | Что делает |
|---|---|
| `input` (обязательный) | Папка с исходниками внутри контейнера, например `/work/input` |
| `--out DIR` | Куда писать результаты (по умолчанию `/work/out`) |
| `--numbering source\|synthesis\|series` | Порядок нумерации соединений: как в SDF, по первому синтезу, по сериям (каркас Мурко) |
| `--bins 'ASSAY=SPEC'` | Классы активности для ассая. Повторяется для каждого ассая |
| `--accept-suggestions` | Принять все пункты очереди проверки, у которых ровно одна подсказка по номеру |
| `--llm` | Использовать LLM для разбора сложных таблиц и текстов (нужны переменные из раздела 6) |
| `--markush narrow\|medium\|broad` | Какой вариант формулы Маркуша писать в п. 1 формулы изобретения (по умолчанию `medium`) |
| `--sar-assay ASSAY` | Ассай для SAR-лестницы (K4). По умолчанию первый ассай из `--bins` |
| `--no-markush` | Не строить формулу Маркуша, claims, SAR и отчёт возражений |
| `--verbose` | Показывать сообщения RDKit |

Формат `--bins`: `идентификатор_ассая=МЕТКА: условие; МЕТКА: условие; ...`. Нижняя граница включается,
верхняя нет. Единица по умолчанию нМ. Идентификатор ассая равен заголовку колонки в нижнем регистре без
единиц, например `USP1 IC50 (nM)` превращается в `usp1_ic50`. Список найденных ассаев есть в
`report.json`.

```bash
--bins 'usp1_ic50=A: <50; B: 50-1000; C: 1000-10000; D: >10000' \
--bins 'mda_mb_436_ic50=A: <100; B: 100-1000; C: >=1000'
```

## 6. Конфигурация LLM (необязательно)

LLM подключается через любой OpenAI-совместимый API и вызывается только для извлечения данных из текста
и шлифовки формулировок. Ответы проверяются по исходным данным и кэшируются.

1. Скопируйте `.env.example` в `.env` и заполните цепочку Claude → ChatGPT → Яндекс
   (незаполненный провайдер пропускается):
   ```
   ANTHROPIC_API_KEY=...
   OPENAI_API_KEY=...
   YANDEX_API_KEY=...
   YANDEX_FOLDER_ID=...
   ```
   Либо один OpenAI-совместимый endpoint (Ollama): `LLM_BASE_URL` + `LLM_API_KEY` + `LLM_MODEL`.
2. Запустите с флагом `--llm` (в веб-интерфейсе — галочка в «Дополнительно», если ключи заданы):
   ```bash
   docker compose run --rm patentgen /work/input --out /work/out --llm
   # или
   docker run --rm --env-file .env -v "$PWD/input:/work/input:ro" -v "$PWD/out:/work/out" \
     patentgen /work/input --llm
   ```

Файл `.env` добавлен в `.gitignore`, не коммитьте его. Кэш ответов в compose лежит в томе `llm-cache`.
Чтобы сбросить кэш, выполните `docker volume rm <проект>_llm-cache`.

## 7. Что получается на выходе

| Файл | Содержимое |
|---|---|
| `out/report.json` | Какие файлы и как прочитаны, реестр соединений (номер в патенте, SMILES, InChIKey, исходные коды), таблица «код → номер», очередь ручной проверки, формула Маркуша и все замечания (`issues`) |
| `out/activity.csv` | Только с `--bins`: таблица соединение × ассай с категорией, значением в нМ, исходной записью, числом повторов и предупреждениями |
| `out/markush_comparison.csv` | Сравнение вариантов формулы Маркуша: узкий, средний, широкий |
| `out/claims.txt` | Формула изобретения: п. 1 по выбранному варианту (`--markush`), зависимые пункты из SAR-лестницы, пункт на конкретные соединения (уже с номерами 1..N), композиция, способ применения |
| `out/sar_table.csv` | Только с `--bins`: SAR-таблица. Для каждой переменной и класса заместителей: сколько примеров, сколько из них в лучшей категории, доля активных, лучшее соединение (номер в патенте) |
| `out/examiner_objections.md`, `.docx` | Отчёт «Examiner Objections»: замечания в стиле патентного эксперта (место в тексте, цифры, предложение правки). Это помощник для составления, а не юридическая оценка |

**SAR-лестница (K4)** строит вложенные уровни притязаний по данным активности: broad (классы формулы, у
которых есть примеры) → preferred (класс встречается у ≥ 3 примеров, из них ≥ 50 % в лучшей категории) →
more preferred (≥ 2 примеров, ≥ 70 %) → most preferred (конкретные группы из самых активных соединений) →
species (сами самые активные соединения). Каждый уровень только сужает предыдущий; из них получаются
зависимые пункты в `claims.txt`. В `report.json` (ключ `sar`) есть уровни и «неактивные внутри охвата»:
примеры худшей категории, которые попадают в п. 1, с группой, которая вероятнее всего виновата.

**Отчёт возражений (K5)** проверяет семь вещей: класс в п. 1 без единого примера; расплывчатые термины без
определения («optionally substituted», «heteroaryl», «therapeutically effective amount»); диапазон вроде
C1-6, подтверждённый примерами только из части диапазона; п. 1 шире выбранного варианта; зависимые пункты,
которые не сужают родителя; неактивные примеры внутри охвата; примеры без биоданных. Замечания
отсортированы по важности: high, medium, low.

**Очередь проверки (`review_queue`)**: ссылки на соединения, которые инструмент не связал сам, например
`ISM-037` в таблице при `Example 37` в синтезе. Если у пункта одна подсказка, её можно принять флагом
`--accept-suggestions`. Остальные пункты нужно разобрать вручную.

## 8. Примеры

**Шумный встроенный набор: подтвердить подсказки, нумеровать по синтезу, классы активности по патенту:**

```bash
mkdir -p out
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD/out:/work/out" patentgen \
  /app/data/set01_wo2023083285/messy/inputs --accept-suggestions --numbering synthesis \
  --bins 'usp1_ic50=A: <50; B: 50-1000; C: 1000-10000; D: >10000' \
  --bins 'mda_mb_436_ic50=A: <50; B: 50-1000; C: 1000-10000; D: >10000'
```

**Второй встроенный набор (открытые данные ChEMBL, 24 соединения с IC50):**

```bash
docker run --rm patentgen /app/data/set02_chembl3638592/clean/inputs \
  --bins 'pi3k_ic50=A: <50; B: 50-200; C: >=200'
# «грязный» вариант тех же данных:
docker run --rm patentgen /app/data/set02_chembl3638592/messy/inputs --accept-suggestions \
  --bins 'ic50=A: <50; B: 50-200; C: >=200'
```

Описание набора: `data/set02_chembl3638592/README.md`.

**Собрать тестовый набор из опубликованного патента (`tools/split_patent.py`):**

```bash
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD:/data" --entrypoint python patentgen \
  /app/tools/split_patent.py --patent /data/patent.txt --out /data/set02 --patent-id WO2023XXXXXX
```

**Интерактивная работа с библиотекой (Python REPL или bash внутри образа):**

```bash
docker run --rm -it --entrypoint python patentgen
>>> from patentgen.ingest import ingest_folder
>>> res = ingest_folder("/app/data/set01_wo2023083285/clean/inputs")
>>> len(res.compounds)
12

docker run --rm -it --entrypoint bash patentgen
```

**Разработка без пересборки:** смонтируйте исходники поверх `/app`. Пакет установлен в режиме `-e`, поэтому
правки видны сразу:

```bash
docker run --rm -v "$PWD/src:/app/src" -v "$PWD/tests:/app/tests" \
  --entrypoint python -w /app patentgen -m pytest -q
```

## 9. Частые проблемы

| Симптом | Причина и решение |
|---|---|
| `PermissionError: ... /work/out/...` | Папку `out` создал Docker от root. Создайте её заранее (`mkdir -p out`) и запускайте с `--user "$(id -u):$(id -g)"` (для compose задайте `HOST_UID`/`HOST_GID`) |
| `LLMError: Missing environment variables` | Указан `--llm`, но нет `.env` или `--env-file` |
| Много пунктов в `review_queue` | Коды в таблицах и текстах не совпадают с SDF. Попробуйте `--accept-suggestions`; остальное проверьте вручную |
| `unclassified` и `no_bins_for_assay` в `activity.csv` | Для этого ассая не передан `--bins`, или идентификатор ассая написан иначе |
| Сайт не открывается на http://localhost:8501 | Проверьте `docker compose ps` (статус `healthy`) и `docker compose logs web`; если порт занят: `PATENTGEN_PORT=8080 docker compose up -d` |
| Сборка падает на `pip install` с ошибкой SSL | Корпоративный прокси: см. раздел 2 про `--secret id=ca` |
| Нет `sar_table.csv`, в отчёте возражений пропущены INACTIVE_IN_SCOPE | Не передан `--bins`: без классов активности SAR не считается |
| В SAR-лестнице только broad и most preferred | Мало примеров на класс (нужно ≥ 2–3) или ядро Маркуша дало одну большую переменную R1 (так на set01) |

## 10. Что лежит в репозитории

- `Dockerfile`: образ на `python:3.12-slim-bookworm`, JRE 17 из `eclipse-temurin`, пользователь `app` (uid 1000).
- `docker-compose.yml`: сервис `web` (веб-интерфейс на порту 8501, запускается по `docker compose up`), сервис `patentgen` (консольный прогон, профиль `cli`, монтирует `./input` и `./out`) и сервис `tests` (профиль `test`).
- `docker/pipeline.py`: тонкая обёртка над публичным API из `docs/INTERFACES.md`
  (ingest, registry, bio, markush, render.sections, scope.sar, validate.redteam). Своей логики не добавляет.
- `.env.example`: шаблон настроек LLM.
- `.dockerignore`: в образ не попадают `.git`, `.cache`, `.env` и результаты.
