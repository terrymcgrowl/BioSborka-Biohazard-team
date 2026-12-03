# Public interfaces

## tools/split_patent.py (A1, готово)
Автономный инструмент, не зависит от `models.py`. Строит тестовый набор из опубликованного патента: `inputs/` (что есть у команды) и `gold/` (эталон, в инструмент не подаётся).

CLI:
```
python tools/split_patent.py --patent P --out DIR [--messy --seed N] [--activity F] [--smiles-csv F]
    [--single-value-column X] [--assay-names "a,b"] [--intermediates-json F] [--no-opsin] [--force]
```
Python:
```
build_dataset(text, out_dir, *, converter=None, messy=False, seed=0, activity_override=None,
              single_value_column=None, assay_names=None, smiles_override=None, inline_intermediates=None,
              intermediates_override=None, patent_id="PATENT", force=False) -> dict   # qa report
load_patent_text(path) -> str                      # html / txt / OCR text / pdf
parse_document(text) -> Document                   # .lines .paras .sections
split_examples(paras) -> list[ExampleBlock]        # kind: compound | intermediate | bio | method
parse_activity(lines, single_value_column=None) -> ActivityTable
class_to_interval(letter, bins) -> str             # 'A' -> '<50', 'B' -> '50-1000', 'D' -> '>10000'
OpsinConverter().to_smiles(name) -> str | None ; opsin_available() -> bool ; read_smiles_csv(path) -> dict
```
Выход: `inputs/{structures.sdf, activity*.csv|xlsx, synthesis/*, bio_protocols/*}`; `gold/{claims,markush,summary,background}.txt`, `mapping.json` (код -> номер в патенте, имя, InChIKey), `activity_classes.json`, `qa_report.json`.

Что должны учесть A2/A3/A4:
- активность в наборе №1 записана интервалами-квалификаторами (`<50`, `50-1000`, `>10000`), чисел в патенте нет;
- в `--messy` часть соединений названа в таблице только по имени, часть записей SDF без названия;
- в SDF организаторов у соединения 10 вместо 1-метил-4-CF3-имидазол-2-ила на кубане стоит 5-метил-3-CF3-пиразол-1-ил (формула та же, структура другая); в SDF также 3 соединения без синтеза и данных (13-15 из Table 1);
- в строках 4, 6, 12 таблицы 2 значение есть только в колонке USP1 (подтверждено по оригиналу, набор собран с `--single-value-column usp1`); пустая ячейка MDA-MB-436 = не определялось.

## models.py

Last updated: 2026-11-28, task A0, commit see git log

Status: done. All models are pydantic v2, `extra='forbid'`, `validate_assignment=True`. Import: `from patentgen.models import Compound, ...`

- `Source(file: str, location: str | None = None)` - where a fact came from (file + location); every fact-bearing record carries one
- `Compound(id: str, smiles: str | None = None, inchikey: str | None = None, source_codes: list[str] = [], names: list[str] = [], patent_number: int | None = None)` - one compound; `id` is internal, `patent_number` (>=1) is set only at final render
- `SynthesisRecord(compound_id: str | None = None, compound_ref: str | None = None, text: str, yield_pct: float | None = None, analytics: dict[str, Any] = {}, source: Source)` - synthesis text of one compound; ingest (A2) sets `compound_ref` exactly as written in the source, the registry (A3) sets `compound_id`; at least one of the two is required; `yield_pct` in 0..100 or None
- `AssayProtocol(id: str, name: str, text: str, units: str | None = None, source: Source)` - assay description
- `AssayResult(compound_id: str | None = None, compound_ref: str | None = None, assay_id: str, value: float | None = None, unit: str | None = None, relation: Literal['=', '<', '>', 'range'] = '=', value_max: float | None = None, n_replicates: int | None = None, raw: str | None = None, category: str | None = None, source: Source)` - one measured value; `relation='range'` = interval [value, value_max] (a class published as '50-1000'); `raw` = original cell text ('>10 uM', 'ND'); `category` is set by binning (A4); value None = missing; at least one of compound_id/compound_ref is required
- `ActivityBin(label: str, min: float | None = None, max: float | None = None, unit: str = 'nM', assay_id: str)` - activity category; min/max None = open end; raises ValueError if min > max
- `CompoundLink(compound_ref: str, compound_id: str | None = None, method: Literal['code','structure','fuzzy','manual','none'], confidence: float (0..1), status: Literal['linked','review'] = 'linked', source: Source)` - how a source reference was matched to a compound (A3); status 'review' = manual review queue; 'linked' requires compound_id; stored in `PatentDraft.links`
- `SubstituentClass(name: str, smarts: str, description: str | None = None)` - named substituent class defined by SMARTS
- `Variable(name: str, classes: list[str] = [], allowed_atoms: list[str] = [], description: str | None = None)` - Markush variable with allowed classes/atoms
- `RingClosureRule(variables: list[str], ring_sizes: list[int] = [], ring_types: list[str] = [], description: str | None = None)` - rule that variables may close a ring
- `MarkushSpec(core_smarts: str, variables: list[patentgen.models.Variable] = [], classes: list[patentgen.models.SubstituentClass] = [], ring_closures: list[patentgen.models.RingClosureRule] = [])` - core SMARTS + variables + classes + ring closures
- `MarkushVariant(name: str, spec: MarkushSpec, metrics: dict[str, float] = {})` - named spec variant with metrics (coverage, ...)
- `Claim(number: int, text: str, depends_on: list[int] = [])` - claim; depends_on may reference only earlier claims (ValueError otherwise)
- `ValidationIssue(severity: Literal['info', 'warning', 'error'], code: str, message: str, refs: list[str] = [])` - validator finding; severity in 'info','warning','error'
- `PatentDraft(title: str = '', compounds: list[patentgen.models.Compound] = [], syntheses: list[patentgen.models.SynthesisRecord] = [], protocols: list[patentgen.models.AssayProtocol] = [], results: list[patentgen.models.AssayResult] = [], links: list[patentgen.models.CompoundLink] = [], activity_bins: list[patentgen.models.ActivityBin] = [], markush: patentgen.models.MarkushSpec | None = None, variants: list[patentgen.models.MarkushVariant] = [], claims: list[patentgen.models.Claim] = [], sections: dict[str, str] = {}, issues: list[patentgen.models.ValidationIssue] = [])` - whole draft container (text uses {{cmpd:ID}} placeholders)

Example:
```python
from patentgen.models import Compound, AssayResult, Source
c = Compound(id='c1', smiles=None, source_codes=['ISM-1'])
r = AssayResult(compound_id='c1', assay_id='usp1', value=18.7, unit='nM', source=Source(file='x.csv', location='row 2'))
```

Known limitations: SubstituentClass/Variable/RingClosureRule fields are a first guess (spec gave only names); B-side may extend them. Private base `_Base` is not API.

## llm.py

Last updated: 2026-12-03, task LLM fallback chain

Status: done. Default live chain: Claude (`ANTHROPIC_API_KEY` / `CLAUDE_API_KEY`, optional `CLAUDE_MODEL`, default `claude-sonnet-4-5` via `https://api.anthropic.com/v1`) → ChatGPT (`OPENAI_API_KEY`, optional `OPENAI_MODEL`, default `gpt-4o`) → Yandex GPT (`YANDEX_API_KEY` or `YANDEX_IAM_TOKEN`, optional `YANDEX_FOLDER_ID` / `LLM_PROJECT` as `OpenAI-Project`, default model `yandexgpt/latest`, expanded to the URI `gpt://<folder>/yandexgpt/latest` that Yandex requires; the hop is skipped when no folder id is known). Hops without keys are skipped. A complete `LLM_BASE_URL` + `LLM_API_KEY` + `LLM_MODEL` triple selects a single OpenAI-compatible endpoint and disables the chain (Ollama). Transport / empty-reply `LLMError` on a hop falls through to the next; a hop that failed with 401/403/404 is parked for the client's lifetime, after a timeout/429/5xx for `COOLDOWN_S`=60 s. Invalid JSON is retried on the hop that answered (pin); when its retries are exhausted the client escalates to the next hop with a clean conversation. `LLMClient.usage` counts answered calls per hop (`cache` = disk hits) and goes to `report.json` as `llm_usage`. Live check: `tools/llm_smoke.py`. Reasoning blocks `<think>...</think>` are stripped before JSON parsing; an empty reply raises `LLMError`. temperature 0. Cache: `.cache/<sha256(model, system, prompt, schema)>.json` where `model` is the chain label (`claude:…>openai:…>yandex:…`) or the single endpoint model; only validated replies are cached.

- `complete_json(prompt: 'str', schema: 'dict[str, Any] | type[BaseModel]', system: 'str | None' = None, client: 'LLMClient | None' = None) -> 'Any'`
- `complete_text(prompt: 'str', system: 'str | None' = None, client: 'LLMClient | None' = None) -> 'str'`
- `client_from_env(cache_dir: 'str | Path' = '.cache') -> 'LLMClient'`
- `env_configured() -> 'bool'`
- `class LLMClient(provider: 'Provider', model: 'str', cache_dir: 'str | Path' = '.cache') -> 'None'`
  - `LLMClient.complete_json(prompt: 'str', schema: 'dict[str, Any] | type[BaseModel]', system: 'str | None' = None) -> 'Any'`
  - `LLMClient.complete_text(prompt: 'str', system: 'str | None' = None) -> 'str'`
- `class FakeProvider(responses: 'list[str] | Callable[[list[Message]], str]') -> 'None'`
  - `FakeProvider.chat(messages: 'list[Message]', model: 'str', temperature: 'float') -> 'str'`
- `class HttpProvider(base_url: 'str', api_key: 'str', timeout: 'float' = 120.0, extra_headers: 'dict[str, str] | None' = None) -> 'None'`
  - `HttpProvider.chat(messages: 'list[Message]', model: 'str', temperature: 'float') -> 'str'`
- `class FallbackProvider(hops: 'Sequence[_Hop]') -> 'None'`
  - `FallbackProvider.chat(messages: 'list[Message]', model: 'str', temperature: 'float') -> 'str'`
  - `FallbackProvider.begin_request() -> 'None'`
- `LLMError(RuntimeError)`, `Provider` (Protocol: `chat(messages, model, temperature) -> str`), `MAX_RETRIES = 3`, `LLM_ENV_KEYS`

Behaviour: `complete_json` accepts a JSON-schema dict (returns dict) or a pydantic class (returns instance). Invalid JSON/schema -> up to 3 retries (4 calls max), the bad reply and the validation error are fed back; then `LLMError`. Missing env vars -> `LLMError`. Errors never contain the API key.

Example:
```python
from patentgen.llm import LLMClient, FakeProvider, complete_json
c = LLMClient(FakeProvider(['{"n": 1}']), model='m', cache_dir='/tmp/c')
complete_json('give n', {'type':'object','properties':{'n':{'type':'integer'}},'required':['n']}, client=c)  # {'n': 1}
```

Known limitations: stdlib HTTP only (no streaming); 429/5xx on a hop fall through to the next provider rather than backing off; no cache expiry (delete `.cache/` to refresh). Python 3.11+ required by pyproject (tested on 3.12). Claude uses Anthropic's OpenAI-compatible `/v1/chat/completions`, not the native Messages API.

## markush/core.py
Last updated: 2026-11-29, task B1, commit: B1 (этот коммит; хэш см. `git log`)
Status: done

Общее ядро (MCS), разложение на R-группы, классы заместителей, проверка покрытия. **Без LLM**: всё считает RDKit.
Важно: `SubstituentClass`, `Variable`, `MarkushSpec` здесь — собственные pydantic-модели модуля, НЕ `patentgen.models.*` (там другая, плоская форма). Конвертер: `to_models_spec`.

Конвейер: `standardize_mol` → `find_common_core` → `decompose` → `build_spec` → `covers`. Одной командой: `build_markush`.

### Функции
```python
def standardize_mol(mol: Chem.Mol, ref: str = '', *, canonical_tautomer: bool = True) -> tuple[Chem.Mol | None, list[ValidationIssue]]
def prepare_series(mols: Sequence[Chem.Mol | None], ids: Sequence[str] | None = None, *, canonical_tautomer: bool = True) -> tuple[list[Chem.Mol | None], list[str], list[ValidationIssue]]
def find_common_core(mols: Sequence[Chem.Mol], *, timeout: int = 30) -> CoreResult
def decompose(mols: Sequence[Chem.Mol | None], core: str | CoreResult | None = None, ids: Sequence[str] | None = None, *, canonical_tautomer: bool = True, timeout: int = 30) -> DecompositionResult
def build_spec(decomp: DecompositionResult) -> MarkushSpec
def build_markush(mols: Sequence[Chem.Mol | None], ids: Sequence[str] | None = None, *, canonical_tautomer: bool = True, timeout: int = 30) -> MarkushResult
def classify_group(fragment: str | Chem.Mol) -> SubstituentClass
def covers(spec: MarkushSpec, mol: Chem.Mol, ref: str = '') -> tuple[bool, list[str]]
def validate_spec(spec: MarkushSpec) -> list[ValidationIssue]
def to_models_spec(spec: MarkushSpec) -> pg_models.MarkushSpec
```

| Функция | Назначение | Вход / выход | Ошибки и предупреждения |
|---|---|---|---|
| `standardize_mol` | рабочая копия: Cleanup, наибольший органический фрагмент (соли), нейтрализация, канонический таутомер, снятие стереохимии, без явных H | `Mol` → `(Mol \| None, issues)`; вход не меняется | не бросает; issues: `SALT_STRIPPED` (info), `STEREO_IGNORED` (info, только для заданной стереохимии), `TAUTOMER_FAILED` (warning), `STANDARDIZE_FAILED` (error → `None`) |
| `prepare_series` | `standardize_mol` для списка; `None` и сбои остаются `None` | → `(mols, ids, issues)`; ids по умолчанию `m1, m2…` | `MOLECULE_MISSING` (error); `ValueError` при разной длине mols и ids |
| `find_common_core` | MCS: сравнение по элементам и порядку связей, `ringMatchesRingOnly` + `completeRingsOnly`; одиночные атомы колец, чьё кольцо не вошло в ядро, отсекаются (иначе кольцо в R-группе оказалось бы разрезанным) | `[Mol]` → `CoreResult(smarts, num_atoms, num_bonds, canceled)` | `ValueError` при < 2 молекул; нет общего ядра → `smarts=''`; `canceled=True` при тайм-ауте |
| `decompose` | стандартизация + (поиск) ядра + `RGroupDecomposition`; ядро с точками присоединения `[*:n]`; для каждого соединения группа на каждой позиции, **включая H** (`'[H][*:n]'`) | `core`: `None` (искать), `CoreResult` или SMARTS без точек → `DecompositionResult` | не бросает; `CORE_NOT_FOUND` (warning, соединение в `unmatched`), `NO_COMMON_CORE`, `RGD_FAILED`, `TOO_FEW_MOLECULES` (error), `CORE_TOO_SMALL`, `CORE_SEARCH_TIMEOUT` (warning) |
| `build_spec` | `DecompositionResult` → `MarkushSpec`: по переменной объединённые классы всех групп (мин/макс число C, флаг замещённости), замыкания колец, глоссарий из классов (код, не LLM) | → `MarkushSpec` | — |
| `build_markush` | всё сразу | → `MarkushResult(spec, decomposition, core, issues)` | `ValueError` если валидных молекул < 2 |
| `classify_group` | класс одного фрагмента с `[*]`/`[*:n]` по SMARTS и числу атомов; стереохимия игнорируется | `str \| Mol` → `SubstituentClass` (`min_c == max_c` = число C) | `ValueError`: не разбирается или нет точки присоединения |
| `covers` | покрывает ли спецификация молекулу: стандартизация, разложение по `core_smarts` (группа в позиции без переменной — отказ), проверка каждой группы по `allowed` | → `(bool, reasons)`; причина начинается с имени переменной: `'R2: group O=[N+]([O-])[*:2] (nitro) is not allowed: class not allowed; allowed: …'` | не бросает: плохой SMARTS/молекула → `(False, [причина])` |
| `validate_spec` | проверка спецификации | → `list[ValidationIssue]` | `CORE_SMARTS_INVALID`, `CLASS_SMARTS_INVALID` (error); `ATTACHMENT_WITHOUT_VARIABLE`, `VARIABLE_WITHOUT_ATTACHMENT`, `NO_ALLOWED_CLASSES` (warning); `VARIABLE_KIND_NOT_CHECKED` (info) |
| `to_models_spec` | перевод в `patentgen.models.MarkushSpec` | → `models.MarkushSpec` | с потерями: диапазоны размеров и флаги — только в имени/описании класса; у классов без SMARTS он пустой; kind и position теряются |

### Классы данных
```python
class SubstituentClass(BaseModel)  # fields: type: <class 'str'>, min_c: <class 'int'> = 0, max_c: int | None, optionally_substituted: <class 'bool'> = False, smarts: str | None
class Variable(BaseModel)  # fields: name: <class 'str'>, kind: typing.Literal['substituent', 'ring', 'atom', 'index'] = 'substituent', allowed: list[patentgen.markush.core.SubstituentClass], position: int | None, description: str | None
class Closure(BaseModel)  # fields: variables: list[str], ring_sizes: list[int], description: str | None
class MarkushSpec(BaseModel)  # fields: core_smarts: <class 'str'>, variables: dict[str, patentgen.markush.core.Variable], closures: list[patentgen.markush.core.Closure], glossary: dict[str, str]
class CoreResult  # dataclass(smarts: str, num_atoms: int, num_bonds: int, canceled: bool)
class CompoundDecomposition  # dataclass(index: int, compound_id: str, smiles: str, groups: dict[str, str], classes: dict[str, SubstituentClass])
class DecompositionResult  # dataclass(core_query_smarts: str, core_smarts: str, positions: list[str], rows: list[CompoundDecomposition], unmatched: list[str], closures: dict[tuple[str, ...], set[int]], issues: list[ValidationIssue])
class MarkushResult  # dataclass(spec: MarkushSpec, decomposition: DecompositionResult, core: CoreResult, issues: list[ValidationIssue])
```
- `SubstituentClass`: `type` (hydrogen, halo, hydroxy, oxo, thioxo, cyano, nitro, amino, alkoxy, aryloxy, sulfanyl, sulfonyl, carboxy, carbamoyl, acyl, alkyl, haloalkyl, heteroalkyl, alkenyl, alkynyl, cycloalkyl, heterocycloalkyl, aryl, heteroaryl, arylalkyl, heteroarylalkyl, cycloalkylalkyl, heterocycloalkylalkyl, closure, other, literal), `min_c`/`max_c` — число атомов C, `optionally_substituted`, `smarts` (якорь — атом `[#0]`; для `literal` — точная группа). Свойство `.label` даёт текст вида `C1-6 alkyl`. Допускается `alkyl` с флагом замещённости для `haloalkyl`.
- `Variable`: `kind` ∈ substituent | ring | atom | index; `position` — номер `[*:n]` в `core_smarts`. `ring` проверяется как `substituent`; `atom` и `index` только хранятся (см. ограничения).
- `MarkushSpec` валидируется: ключ = имя переменной, замыкания ссылаются на существующие переменные. JSON: `model_dump_json()` / `model_validate_json()`.

### Пример
```python
from rdkit import Chem
from patentgen.markush.core import build_markush, covers
mols = [Chem.MolFromSmiles(s) for s in ("Cn1ncc2cc(Cl)ccc12", "CCn1ncc2cc(F)ccc12", "c1ccc2[nH]ncc2c1")]
res = build_markush(mols, ["a", "b", "c"])
res.spec.core_smarts          # ядро с [*:1] [*:2]
res.spec.glossary             # {'R1': 'hydrogen; C1-2 alkyl', 'R2': 'hydrogen; halo'}
ok, reasons = covers(res.spec, Chem.MolFromSmiles("Cn1ncc2cc([N+](=O)[O-])ccc12"))
# ok == False; reasons[0].startswith('R2:') and 'nitro' in reasons[0]
```

Приватные помощники (не API): `_trim_partial_rings`, `_attach_points`, `_strip_attachments`, `_smiles_keep_h`, `_ring_systems`, `_arylalkyl_type`, `_merge_classes`, `_class_accepts`, `_why_not`, `_explain_no_match`, `_check_closure`, `_closure_ring_size`, `_rgd_params`, `_norm_fragment`, `_canon`.

Known limitations:
- **Стереохимия не моделируется**: из рабочей копии она удаляется (info `STEREO_IGNORED`); энантиомеры и E/Z-изомеры неразличимы при разложении и проверке покрытия.
- Ядро — строгий MCS по элементам: если в серии меняется элемент в кольце (C/N в бицикле), общее ядро получается малым, а варьирующийся бицикл целиком попадает в одну R-группу (так на примере ISM_mols: ядро — 4-циклопропил-6-метоксипиримидин, 11 атомов, одна переменная R1). Переменные `atom` (X = C или N) автоматически не выводятся.
- Флаги `R`/`!R` из SMARTS MCS остаются в `core_smarts` — ядро жёсткое: лишняя группа на атоме ядра без переменной отвергается.
- Виды `atom` и `index` в `covers` не проверяются (только `validate_spec` сообщает об этом); `ring` проверяется как `substituent`.
- Замыкания колец: размер кольца считается как число атомов группы по кратчайшему пути + число атомов ядра по кратчайшему пути; поддержаны замыкания по двум точкам присоединения.
- Класс — по числу атомов C всей группы; группы вне таблицы типов получают `other` и в спецификации становятся `literal` (точное совпадение). Каркасы типа кубана классифицируются как `cycloalkyl` (без учёта мостиков).
- Канонизация таутомеров RDKit может менять форму записи (например, NH-таутомер) — одинаково для всей серии, но структура в спецификации может отличаться от нарисованной.
- Имена позиций `R1…Rn` задаёт RGroupDecomposition (порядок обнаружения), а не химик; в пределах одного запуска они стабильны.
- Покрытие считается по классам и диапазонам размеров, а не по перечислению: спецификация, построенная из серии, может покрывать молекулы, которых в серии не было.

## markush/variants.py
Last updated: 2026-11-30, task B2-3, commit: B2-3 (этот коммит; хэш см. `git log`)
Status: done

Три варианта формулы Маркуша (NARROW / MEDIUM / BROAD) из одной таблицы R-групп + метрики, таблица сравнения и текстовое резюме. Зависит от `markush/core.py` (B1): `covers`, `classify_group`, `SubstituentClass`, `MarkushSpec`. **LLM по умолчанию не используется**; если включён, он только предлагает классы, а каждое предложение проверяется кодом (`covers()` на всех соединениях + вложенность в BROAD).

Правила обобщения лежат в `src/patentgen/markush/config/variants_rules.json` (JSON, т.к. `pyyaml` нет в зависимостях): размерные «корзины» (alkyl C1-3 → C1-4), широкие классы BROAD и их формулировки («5-10 membered heteroaryl, optionally substituted»), ограничения размера колец (SMARTS), параметры оценки размера.

Определения: позиция *варьирует*, если в примерах ≥ `min_distinct_groups_to_vary` (по умолчанию 2) различных групп (H считается группой). На не варьирующих позициях все три варианта одинаковы (= NARROW).
- NARROW: класс `hydrogen` + по одному `literal` на каждую наблюдаемую группу.
- MEDIUM: группы одного типа объединяются в класс; для типов из `medium.size_rules` при ≥ `min_distinct_groups_to_generalize` различных группах верхняя граница округляется вверх до корзины; остальные — диапазон наблюдаемых размеров; F/Cl/Br → `halo`.
- BROAD: наблюдаемый тип → широкий класс из `broad.classes` (границы расширяются до наблюдаемых, если нужно); необязательные `broad.companions` добавляют классы без примеров.

### Функции
```python
def default_rules_path() -> Path
def load_rules(path: str | Path | None = None) -> VariantRules
def table_from_frame(core_smarts: str, frame: pd.DataFrame, closures: Sequence[mk.Closure] = ()) -> RGroupTable
def table_from_decomposition(decomp: mk.DecompositionResult) -> RGroupTable
def group_key(fragment: str) -> str
def observations(frame: pd.DataFrame, position: str, issues: list[ValidationIssue]) -> list[Obs]
def class_subsumes(outer: mk.SubstituentClass, inner: mk.SubstituentClass) -> bool
def ring_smarts_for(typ: str, obs: Sequence[Obs], rules: VariantRules, variable: str, issues: list[ValidationIssue], explicit: str | None = None) -> str | None
def build_narrow(table: RGroupTable) -> mk.MarkushSpec
def build_medium(table: RGroupTable, rules: VariantRules | None = None) -> tuple[mk.MarkushSpec, list[ValidationIssue]]
def build_broad(table: RGroupTable, rules: VariantRules | None = None) -> tuple[mk.MarkushSpec, list[ValidationIssue]]
def alkyl_radical_counts(max_carbons: int) -> list[int]
def count_alkyl_radicals(n_carbons: int) -> int
def estimate_class_size(cls: mk.SubstituentClass, rules: VariantRules, *, alkyl_counts: list[int] | None = None) -> tuple[int, bool]
def estimate_spec_size(spec: mk.MarkushSpec, rules: VariantRules) -> tuple[int, int]
def check_estimate_order(estimates: dict[str, int]) -> list[ValidationIssue]
def evaluate_variant(name: str, spec: mk.MarkushSpec, table: RGroupTable, rules: VariantRules) -> VariantMetrics
def check_nesting(narrow: mk.MarkushSpec, medium: mk.MarkushSpec, broad: mk.MarkushSpec) -> NestingReport
def propose_generalizations(table: RGroupTable, medium: mk.MarkushSpec, client: llm_mod.LLMClient | None = None) -> list[Proposal]
def apply_proposals(table: RGroupTable, medium: mk.MarkushSpec, broad: mk.MarkushSpec, proposals: Sequence[Proposal]) -> tuple[mk.MarkushSpec, list[ProposalOutcome]]
def comparison_table(metrics: dict[str, VariantMetrics], nesting: NestingReport) -> pd.DataFrame
def support_table(metrics: dict[str, VariantMetrics]) -> pd.DataFrame
def summarize_tradeoff(metrics: dict[str, VariantMetrics], nesting: NestingReport) -> str
def build_variants(table: RGroupTable, rules: VariantRules | None = None, *, use_llm: bool = False, client: llm_mod.LLMClient | None = None) -> VariantSet
```

| Функция | Назначение | Вход / выход | Ошибки и предупреждения |
|---|---|---|---|
| `load_rules` | чтение и проверка файла правил | путь или `None` (файл пакета) → `VariantRules` | `ValueError` (pydantic) на неверный SMARTS/лишние ключи, `OSError` |
| `table_from_decomposition` | таблица R-групп из `build_markush(...).decomposition` | → `RGroupTable` | не бросает кроме `ValueError` при пустой таблице; `COMPOUND_NOT_IN_TABLE` (warning) для не совпавших с ядром |
| `table_from_frame` | таблица из DataFrame | → `RGroupTable` | `ValueError`: пусто / нет `smiles` / нет колонок `R<n>` / дубли id |
| `build_narrow`, `build_medium`, `build_broad` | один вариант | → `MarkushSpec` (medium/broad ещё и `issues`) | `RING_RESTRICTION_DROPPED` (warning), `BROAD_CLASS_EXTENDED` (info), `MISSING_GROUP`/`GROUP_UNPARSABLE` (warning) |
| `class_subsumes` | лежит ли класс `inner` целиком в `outer` (консервативно) | → `bool` | не бросает |
| `estimate_class_size` / `estimate_spec_size` | оценка числа соединений: точный счёт для hydrogen/halo/unsubstituted alkyl, alkoxy (перебор RDKit), cycloalkyl; прочие классы — эвристический вес из правил (`is_open=True`) | → `(count, is_open)` / `(total, n_open)` | оценка — верхняя грубая граница (классы одной переменной не пересекаются, переменные независимы) |
| `evaluate_variant` | покрытие (через `covers`), оценка, поддержка классами | → `VariantMetrics` | не бросает; `COVERAGE_LOSS` (error) если покрытие < 100 % |
| `check_nesting` | NARROW ⊆ MEDIUM ⊆ BROAD по классам | → `NestingReport` | нарушения в `violations` |
| `propose_generalizations` | запрос предложений у LLM через `llm.complete_json` (в LLM уходят только имена переменных, наблюдаемые фрагменты SMILES и метки классов) | → `list[Proposal]` | `llm.LLMError` |
| `apply_proposals` | проверка и применение предложений к копии MEDIUM | → `(spec, outcomes)` | отклоняет: неизвестная переменная/тип, класс вне BROAD, несуществующая метка в `replaces`, уже покрыт, потеря покрытия (`covers`) |
| `comparison_table` / `support_table` | таблицы сравнения / поддержки по классам | → `DataFrame` | — |
| `summarize_tradeoff` | резюме «ширина vs поддержка» по шаблону, только вычисленные числа | → `str` | — |
| `build_variants` | всё сразу | `use_llm=False` по умолчанию → `VariantSet` | не бросает на данных; `LLM_FAILED` (warning), `NESTING_VIOLATION`, `COVERAGE_LOSS` (error), `ESTIMATE_NOT_MONOTONE` (warning) |

Колонки `VariantSet.comparison` (индекс narrow/medium/broad): `n_input, n_covered, coverage, est_covered_compounds, breadth_vs_narrow, est_open_classes, example_density, n_classes, n_supported_classes, support_share, n_weak_classes, weak_classes, nested_in_next`.

### Классы данных
- `RGroupTable` — dataclass: core_smarts: str, frame: DataFrame (индекс = id соединения; колонки `smiles`, `R1`…), closures: list[Closure], issues; свойство `positions`
- `VariantRules` — pydantic (extra=forbid): min_distinct_groups_to_vary, ring_smarts, medium (MediumRules), broad (BroadRules), estimate (EstimateRules); также `ClassSpec`, `SizeRule`
- `VariantMetrics` — dataclass: name, n_input, n_covered, coverage, uncovered{id→причины}, est_compounds, est_open_classes, example_density, n_classes, n_supported, support_share, weak_classes ['R1: C1-2 alkoxy'], class_support[ClassSupport], issues
- `ClassSupport` — dataclass: variant, variable, label, n_examples, compound_ids, weak
- `NestingReport` — dataclass: narrow_in_medium, medium_in_broad, violations; свойство `ok`
- `Proposal / GeneralizationProposals` — pydantic-схема ответа LLM: variable, type, min_c, max_c, optionally_substituted, replaces (метки заменяемых классов), rationale
- `ProposalOutcome` — dataclass: variable, label, accepted, reason
- `VariantSet` — dataclass: specs{'narrow','medium','broad'→MarkushSpec}, metrics, nesting, comparison (DataFrame), support (DataFrame), summary (str), proposals, issues
- `Obs` — dataclass: одна наблюдаемая группа (compound_id, fragment, key, cls, mol)

### Пример
```python
from rdkit import Chem
from patentgen.markush import core as mk, variants as vr
res = mk.build_markush(mols, ids)                       # B1
table = vr.table_from_decomposition(res.decomposition)
vs = vr.build_variants(table)                           # vs = vr.build_variants(table, use_llm=True, client=client) — с проверкой предложений
print(vs.comparison); print(vs.summary)
assert vs.nesting.ok and all(m.coverage == 1.0 for m in vs.metrics.values())
medium_spec = vs.specs["medium"]                        # markush.core.MarkushSpec
```

Known limitations:
- Опирается на приватные помощники `markush/core.py` (`_class_accepts`, `_smiles_keep_h`, `_canon`, `_SUBSUMES`, `_RING_TYPES`, `_NO_SIZE_TYPES`, `_HALOGENS`); при их изменении в B1 тесты `test_support_matches_covers_probe` и `test_class_subsumes_*` это покажут. Желательно сделать их публичными в core.
- Размер кольца в `SubstituentClass` не моделируется; формулировки «5-10 membered» / «C3-8 cycloalkyl» обеспечиваются SMARTS-ограничением по наименьшему кольцу присоединённого атома (`ring_smarts`); если наблюдаемая группа его нарушает, ограничение снимается с предупреждением. Это приближение, оно не подсчитывает ring members всей системы.
- Оценка числа соединений — порядок величины: «открытые» классы получают эвристический вес из правил (не химические данные); пересечения классов, стереохимия, замыкания колец и химическая реализуемость не учитываются. Абсолютные числа для BROAD нельзя цитировать в тексте заявки.
- Проверка вложенности консервативна (по классам, не по множествам соединений): класс, лежащий в объединении нескольких внешних классов, может быть признан нарушением.
- «Поддержка» — наличие ≥ 1 примера у класса; её дополняет `example_density` (доля примеров от оценки охвата). Классы без примеров возникают только из `broad.companions` и принятых предложений LLM.
- Названия групп (метил и т. п.) здесь не генерируются: глоссарий NARROW содержит SMILES групп; имена — задача рендера.
- Файл правил находится внутри пакета; для установки не в режиме `-e` в `pyproject.toml` нужно добавить package-data для `markush/config/*.json` (не входит в эту задачу).
- Стереохимия не моделируется (ограничение `core`).

## render/sections.py
Last updated: 2026-12-01, task B3, commit: B3 (этот коммит; хэш см. `git log`)
Status: done

Английский текст патентной заявки из структурированных данных: `summary()`, `detailed_description()`, `examples()`, `claims()`. Весь текст = детерминированные шаблоны + данные (`MarkushSpec`, соединения, синтез, протоколы, категории активности). Структуры, формулы, покрытие Маркуша (`markush.core.covers`) и категории считает код; номера соединений нигде не пишутся, только `{{cmpd:ID}}`. **LLM** (`llm.complete_text`) может только перефразировать «связующие» абзацы (`polish=True`); ответ принимается лишь если `check_preserved` не нашёл расхождений, иначе остаётся текст шаблона. Пункты формулы, определения переменных, процедуры, таблицы и легенды в LLM не уходят никогда. Зависимости: `markush.core`, `markush.variants.class_subsumes`, `models`, `llm`. Модули A (`registry`, `bio.binning`) не импортируются: их результаты принимаются через `activity_from_results` / `activity_from_binning` (duck typing).

### Плейсхолдеры и разметка текста
`{{cmpd:ID}}` номер соединения; `{{structure:ID}}` рисунок соединения (отдельная строка); `{{formula:I}}` рисунок формулы Маркуша (отдельная строка); `{{group:SMILES}}` рисунок группы (`*` = точка присоединения; для классов `literal`). Строка `## ...` = заголовок, строки `|...|` = таблица (pipe), абзацы разделены пустой строкой. Номер таблицы активности: `ACTIVITY_TABLE_NUMBER = 1`.

### Входные данные
```python
@dataclass AssayInfo(id: str, label: str, measure: str = "IC50", protocol_id: str | None = None)
@dataclass ActivityCell(category: str | None, sources: list[Source] = [])
@dataclass UseSpec(target: str | None = None, disease: str | None = None)      # задаёт пользователь, из данных не угадывается
@dataclass Narrowing(restrictions: dict[str, list[mk.SubstituentClass]], depends_on: int | None = None)
    # depends_on: 1 = пункт Маркуша (по умолчанию), i + 2 = narrowings[i]
@dataclass SectionContext(spec: mk.MarkushSpec, compounds: list[Compound], syntheses=[], protocols=[], assays=[],
                          bins: list[ActivityBin]=[], activity: dict[(compound_id, assay_id), ActivityCell]={},
                          use=UseSpec(), narrowings=[], formula_label="I", check_coverage=True,
                          include_intermediates=True, include_formula_line=True)
```
Соединения сортируются по `patent_number`, если он задан у всех, иначе остаётся порядок ввода. Контекст не изменяется.

### Результаты
```python
@dataclass SectionResult(text: str, issues: list[ValidationIssue], sources: list[Source], polished: int, rejected: int)
@dataclass ClaimsResult(claims: list[models.Claim], text: str, issues: list[ValidationIssue])
@dataclass SectionsBundle(summary, detailed_description, examples: SectionResult; claims: ClaimsResult)
    .sections -> {"SUMMARY", "DETAILED DESCRIPTION", "EXAMPLES": str};  .issues -> list (без дублей)
@dataclass ExampleBlock(heading, compound_id, name, formula, calc_mh, entries: list[ExampleEntry]); .sources
@dataclass ExampleEntry(procedure, yield_pct, lines, source)
@dataclass PolishOutcome(text, used, problems, failed)
```

### Функции
```python
def summary(ctx: SectionContext, *, polish: bool = False, client: llm.LLMClient | None = None) -> SectionResult
def detailed_description(ctx: SectionContext, *, polish: bool = False, client: llm.LLMClient | None = None) -> SectionResult
def examples(ctx: SectionContext, *, polish: bool = False, client: llm.LLMClient | None = None) -> SectionResult
def claims(ctx: SectionContext) -> ClaimsResult
def build_sections(ctx: SectionContext, *, polish: bool = False, client: llm.LLMClient | None = None) -> SectionsBundle
def store_in_draft(draft: PatentDraft, bundle: SectionsBundle) -> None
def check_claims(claim_list: Sequence[Claim], spec: mk.MarkushSpec, known_ids: set[str] | None = None) -> list[ValidationIssue]
def build_example_blocks(ctx: SectionContext) -> tuple[list[ExampleBlock], list[ValidationIssue]]
def variable_definitions(spec: mk.MarkushSpec, restrictions: Mapping[str, Sequence[mk.SubstituentClass]] | None = None) -> list[str]
def class_phrase(cls: mk.SubstituentClass, kind: str = "substituent") -> str
def join_list(items: Sequence[str], conj: str = "and") -> str
def format_legend(bins: Sequence[ActivityBin], measure: str = "IC50") -> str
def narrowings_from_spec(base: mk.MarkushSpec, narrow: mk.MarkushSpec) -> tuple[list[Narrowing], list[ValidationIssue]]
def activity_from_results(results: Sequence[AssayResult]) -> tuple[dict[tuple[str, str], ActivityCell], list[ValidationIssue]]
def activity_from_binning(binning: Any, results: Sequence[AssayResult] | None = None) -> tuple[dict[tuple[str, str], ActivityCell], list[ValidationIssue]]
def check_preserved(original: str, polished: str) -> list[str]
def polish_paragraph(text: str, client: llm.LLMClient | None = None) -> PolishOutcome
def ph(kind: str, value: str) -> str          # '{{kind:value}}'; не входит в __all__, но стабилен
POLISH_SYSTEM: str;  ISSUE_CODES: frozenset[str]
```
Назначение и правила:
- `claims`: п. 1 `A compound of Formula (I), or a pharmaceutically acceptable salt thereof, {{formula:I}} wherein: each R1 is independently selected from ...;`; зависимые пункты только сужают (`The compound of claim 1, wherein R3 is halo or C1 alkyl.`), каждый класс проверяется на вложение в родителя (`class_subsumes`), иначе пункт не пишется + `NARROWING_NOT_WITHIN_PARENT`; соединения, покрытые п. 1 (`covers`), идут одним зависимым пунктом `... selected from the group consisting of compound {{cmpd:a}}, compound {{cmpd:b}}, and ...`, непокрытые или без структуры — отдельным независимым пунктом + warning; затем композиция (`any one of claims 1 to K`) и методы (`inhibiting <target>`, `treating <disease>`; без `UseSpec` — общий метод + `USE_NOT_SPECIFIED`). Пункты никогда не уходят в LLM; `claims()` сам прогоняет `check_claims`.
- `variable_definitions`: переменные с одинаковым списком классов объединяются (`each of R1 and R3 is ...`), одно-классовые: `R2 is C1-3 alkyl`, атомные: `X1 is N or C`, замыкания колец: `R1 and R2 may be taken together ... to form a 5- or 6-membered ring`. Одни и те же строки идут в п. 1, в SUMMARY и в DETAILED DESCRIPTION.
- `examples`: процедуры и протоколы дословно из источников; формула и расчётный [M+H]+ из RDKit; найденный [M+H]+ сравнивается с расчётным (допуск 0.5, иначе `MH_MISMATCH`); таблица `| Example No. | <assay> ... |` с буквами категорий (пустая ячейка = нет категории, `ACTIVITY_MISSING`), легенда `A: IC50 < 50 nM; B: 50 nM ≤ IC50 < 1000 nM; ...` (формат как `bio.binning.legend_text`; одна легенда, если бины ассаев совпадают). Промежуточные продукты (записи без `compound_id`) идут первыми.
- `check_preserved(original, polished)` → список проблем (пусто = ок): одинаковые мультимножества плейсхолдеров, токенов с цифрами и аббревиатур, меток `Formula (X)` и `category X`; нет новых ссылок (`et al`, `doi`, URL); то же число строк; длина 0.4–2.5×.
- `store_in_draft`: пишет `draft.sections` (3 ключа), `draft.claims`, заменяет прежние issues с кодами из `ISSUE_CODES`.
- Коды issues: `VARIABLE_UNDEFINED`(error), `CLAIM_*`(error), остальные warning: `NARROWING_*`, `COMPOUND_NOT_COVERED`, `COVERAGE_UNKNOWN`, `COMPOUND_BAD_SMILES`, `USE_NOT_SPECIFIED`, `RESULT_NOT_LINKED`, `ACTIVITY_*`, `NO_BINS`, `NO_SYNTHESIS`, `NO_STRUCTURE`, `SYNTHESIS_COMPOUND_UNKNOWN`, `PROCEDURE_NOT_ENGLISH`, `MH_MISMATCH`, `ANALYTICS_UNRENDERABLE`, `ASSAY_PROTOCOL_MISSING`, `POLISH_REJECTED`, `POLISH_FAILED`.

Пример:
```python
from patentgen.render import sections as sec
ctx = sec.SectionContext(spec=result.spec, compounds=compounds, syntheses=syn, protocols=prots,
                         assays=[sec.AssayInfo("usp1", "USP1 IC50", protocol_id="A1")], bins=bins,
                         activity=cells, use=sec.UseSpec(disease="cancer"))
bundle = sec.build_sections(ctx)               # без LLM; polish=True, client=... включает перефразирование
sec.store_in_draft(draft, bundle)
print(bundle.claims.text)                      # '1. A compound of Formula (I), ...'
```

Known limitations: (1) названия групп и соединений не генерируются (нет IUPAC-неймера): группы-литералы выводятся как `{{group:SMILES}}`, имя в заголовке примера берётся только из `Compound.names`; (2) тексты процедур и протоколов воспроизводятся как в источнике, перевод не делается: не-английский текст даёт `PROCEDURE_NOT_ENGLISH`; (3) в DETAILED DESCRIPTION нет общего определительного текста (alkyl, salts, дозировки): он не выводится из данных; (4) цель и заболевание для method-пунктов берутся только из `UseSpec`; (5) переменные вида `X1`, `m`, `n` поддержаны минимально: атомные классы задаются как `literal` с SMARTS одного атома (`[#7]`), индексы — только через `Variable.description`; (6) имена переменных, совпадающие с `C<digits>`, не проверяются `check_claims` (конфликт с размерами классов); (7) «самый активный» бин считается только для мер IC50/EC50/Ki/Kd/GI50/CC50 (меньше = сильнее); (8) легенда сортирует бины с учётом единиц pM/nM/uM/mM, неизвестная единица считается нМ.

## patentgen.ingest (A2, готово)
```
ingest_folder(root, *, llm: LLMClient | None = None) -> IngestResult      # обходит папку; 'gold' никогда не читается
IngestResult: compounds, sdf_records, syntheses, protocols, results, issues, tables, files; .to_draft() -> PatentDraft
read_sdf(path, *, root=None) -> (list[SdfRecord], list[ValidationIssue])
read_table_file(path, *, root=None, llm=None) -> (list[AssayResult], list[ValidationIssue], list[TableReport])
read_text_file(path, *, kind='synthesis'|'protocol'|None, root=None, llm=None, header_re=None)
    -> (list[SynthesisRecord], list[AssayProtocol], list[ValidationIssue])
parse_value(cell, default_unit=None, decimal_comma=False) -> ParsedValue   # patentgen.ingest.values
classify_text(text) -> 'synthesis' | 'protocol' | 'unknown'
```
Что ингест гарантирует (A3, A4, A5 на это опираются):
- **Ссылки на соединения не нормализуются.** В `SynthesisRecord`/`AssayResult` стоит `compound_ref` ровно как в источнике («CPD-007», «Example 12», «Соединение 1», химическое название), `compound_id` = None до A3. Пробелы по краям обрезаются.
- **Соединения** из SDF: `Compound.id = "sdf:<имя файла>:<n>"`, `smiles` канонический, `inchikey`, `source_codes` из названия записи и свойств вида code/id/label, `names` из свойств name/iupac. Название записи, совпадающее с именем файла или одинаковое у всех записей, кодом не считается (info `sdf_title_not_a_code`). Солей не склеивает (info `sdf_multi_fragment`). Нечитаемая запись пропускается с error `sdf_unparsable`.
- **Значения:** `>10 uM` -> relation '>', value 10, unit 'uM'; `12 ± 3` -> '=' 12 (SD отбрасывается, info `sd_dropped`); `50-1000` -> relation 'range', value 50, value_max 1000; `>=`/`<=` -> '>'/'<' с предупреждением `ge_approximated`/`le_approximated`; `ND`, `n.d.`, `NT` -> value None, raw сохранён; пустая ячейка -> результата нет; непонятное -> value None, raw, warning `value_unparsed`; единственная буква (A, B) -> value None, `category` = буква, raw = буква, info `class_without_bounds`. Единицы приводятся к виду nM/uM/mM/pM/%.
- **Таблицы:** строки заголовка в несколько строк, объединённые ячейки, строка-заголовок над шапкой, колонка n (повторы) привязывается к колонке слева, `assay_id` = slug заголовка без единиц («USP1 IC50 (nM)» -> `usp1_ic50`). Колонки определяются эвристикой; LLM спрашивается только если эвристика не справилась, и его ответ проверяется по данным (единица должна быть в таблице). Иначе error `table_columns_unresolved`, ничего не импортируется. `Source.location` = адрес ячейки (`Sheet!B5`).
- **Тексты:** блок на соединение по заголовку (стиль Heading в docx или одиночная строка вида «CPD-007», «Example 12», «Соединение 1», «Intermediate A»). `text` = дословный текст блока без заголовка. Блоки промежуточных соединений: `analytics["block_kind"] = "intermediate"`. `analytics["mh"]` = список [M+H]+ из текста (детерминированно). Выход и прочая аналитика из LLM принимаются, только если значение найдено в тексте блока (`yield_not_verified`, `analytics_not_verified`, `yield_out_of_range` -> поле None + warning). Файл `.docx`, который на самом деле текст, читается как текст (info `docx_is_plain_text`).
- Протокол: `AssayProtocol.id` = slug имени файла (плюс заголовок, если файлов с несколькими протоколами), `units` только из проверенных LLM, иначе None. Файл с двумя методиками без заголовков остаётся одним протоколом.

Для A3: интервалы и классы надо сопоставлять с `ActivityBin` в A4; в наборе №1 `assay_id` у результатов (`usp1_ic50`, `mda_mb_436_ic50`) нужно связывать с протоколами отдельно, ингест этого не делает.


## patentgen.registry (A3, готово)
```
build_from_ingest(ingest_result, *, converter=None, config=None) -> Registry   # OPSIN по умолчанию, если есть Java
build_registry(compounds, refs: list[RefOcc], *, converter=None, config: RegistryConfig | None = None) -> Registry
Registry: compounds, links: list[CompoundLink], review_queue: list[ReviewItem], issues, merged, aliases, numbering
    .by_id(id) .compound_for(file, ref) .attach(syntheses, results) -> (syntheses, results) с заполненным compound_id
    .code_to_number() -> {исходный код: номер в патенте}
assign_numbers(reg, order='source'|'synthesis'|'series'|'activity', *, only=None, activity_keys=None) -> {compound_id: n}
render_placeholders(text, numbering, *, code_to_number=None) -> RenderResult(text, unresolved, leftover)
resolve_manually(reg, ref, compound_id, *, file=None) -> int      # ручное решение для очереди проверки (UI B5)
accept_candidates(reg, why='number', *, file=None) -> int          # подтвердить одним действием все пункты с единственной подсказкой
norm_code(code) -> str ; OpsinConverter().to_smiles(name) ; opsin_available() ; bio.units.to_nM(value, unit)
```
Каскад связывания (каждая связь `CompoundLink` хранит метод и уверенность; неоднозначное не связывается молча):
1. **code** (1.0 точное совпадение, 0.95 после нормализации): регистр, пробелы, общие префиксы (Example/Compound/Cmpd/Cpd/Соединение/№), нули в начале. Префиксы проекта вроде `ISM-` не обобщаются: `ISM-007` != `7`. То же название, дословно: 1.0.
2. **structure** (1.0): название -> OPSIN -> InChIKey; для блока синтеза берётся название продукта из его текста.
3. **code** через **alias** (0.9): коды, выученные по связям `structure` (анонимная запись SDF получает коды из других файлов). Конфликт кодов = error `code_conflict`.
4. **fuzzy** (score/100): только по названиям, только при одинаковых цифрах, уникальном и чётком лидере (порог 92, отрыв 5).
5. **review**: `ReviewItem(compound_ref, file, location, reason, candidates)`; причины: `ambiguous_code`, `form_mismatch` (та же структура в другой форме: соль/стереоизомер), `structure_not_in_sdf`, `ambiguous_fuzzy`, `no_match`. Кандидаты: `code`, `form`, `fuzzy`, `mass` ([M+H]+ из текста совпал с одним соединением), `number` (то же число в коде другого семейства, например `ISM-037` и `Example 37`; сам по себе не связывает).
- Дубликаты: одинаковый InChIKey = слияние с warning `duplicate_structure`; соли (`salt_form`) и стереоизомеры (`stereo_variants`) не сливаются, только warning.
- `Compound.source_codes` = объединение всех кодов, связанных с соединением; `names` пополняются названиями из ссылок.
- Промежуточные соединения (`analytics['block_kind']=='intermediate'`) в реестр не попадают.
- Нумерация: `source` = порядок в реестре (порядок SDF), `synthesis` = порядок первого блока синтеза, `series` = по каркасу Мерка, `activity` = по возрастанию `activity_keys` (IC50 в нМ). Номера 1..N без пропусков, `Compound.patent_number` пишется в реестр.
- `render_placeholders` ничего не знает про `PatentDraft`: B4 вызывает его при экспорте. В `leftover` попадают исходные коды, оставшиеся в тексте; коды, равные новому номеру («Example 12» у соединения 12), и коды из одних цифр не отслеживаются.


## patentgen.bio (A4, готово)
```
bin_results(results: Iterable[AssayResult], bins: Iterable[ActivityBin], *, key='compound_id'|'compound_ref',
            aggregate='geomean'|'mean'|'median' | {assay_id: method}, default_unit=None) -> BinningResult
BinningResult: .table (pandas, строки = соединения, колонки = MultiIndex (assay_id, category|value_nM|raw|n|warning)),
               .cells {(compound, assay): Cell(category, status, value_nM, raw, n, warnings)}, .issues, .category(compound, assay)
legend_text(bins_of_one_assay, measure='IC50') -> 'A: IC50 < 100 nM; B: 100 nM ≤ IC50 < 1000 nM; C: IC50 ≥ 1000 nM'
parse_bins_spec('A: <100; B: 100-1000; C: >=1000', assay_id, unit='nM') -> list[ActivityBin]   # для --bins / UI
to_nM(value, unit) -> float | None        # patentgen.bio.units; None, если единица не известна (никогда не угадывается)
```
Правила (A5, B3 и K4 на них опираются):
- **Границы:** нижняя включена, верхняя исключена (`min <= v < max`): ровно 100 нМ при бинах `<100` и `100-1000` даёт B. Бины могут быть заданы в разных единицах, всё приводится к нМ.
- **Квалификаторы и диапазоны** превращаются в интервалы: `>X`, `<X`, диапазон `a-b`. Категория присваивается, только если ВЕСЬ интервал лежит внутри одного бина (`>10 uM` при открытом верхнем бине C, начинающемся с 1000 нМ, это C). Иначе `unclassified` + warning (`qualifier_ambiguous`, `range_spans_bins`), ничего не угадывается. Несколько квалификаторов пересекаются; пустое пересечение = `conflicting_results`.
- **Повторы:** точки `=` агрегируются (по умолчанию геометрическое среднее, для IC50/Ki; значения <= 0 = warning `geomean_nonpositive`), `n` сохраняется. Число, противоречащее квалификатору того же соединения, = `qualifier_conflict`.
- **Нет данных:** `ND` даёт ячейку без категории (`status='nd'`), а не категорию. Единица не указана = `unit_missing` (подставляется только явным `default_unit`). Класс, опубликованный буквой (`category='B'`, без числа), принимается, только если такой бин существует (`class_label_unknown` иначе).
- Бины: пересечение, дубликаты меток и неизвестная единица = `ValueError`; дыры между бинами = warning `bins_gap`. Для ассая без бинов: `no_bins_for_assay`.
- Результаты без `compound_id` ключуются по `compound_ref` с warning `unlinked_result`; для таблицы Examples вызывайте после `Registry.attach`.


## scope/sar.py (K4, готово)
Last updated: 2026-12-01, task K4 (роль C). Status: done. **Без LLM**: все тексты из шаблонов и посчитанных чисел; номера соединений не пишутся, только `{{cmpd:ID}}`.

SAR-лестница притязаний из данных активности: для каждой переменной и класса (из всех переданных вариантов: broad, medium, narrow) считаются `n_examples`, `n_with_data`, `n_active` (= в лучшей категории), `active_rate`, лучшее соединение. По ним строятся вложенные уровни:

| Уровень | Правило (пороги в `SarConfig`) |
|---|---|
| broad | классы базовой формулы (по умолчанию BROAD), у которых есть хотя бы один пример |
| preferred | `n_with_data >= 3` и `active_rate >= 0.5` |
| more preferred | `n_with_data >= 2` и `active_rate >= 0.7` |
| most preferred | конкретные группы (literal/hydrogen), встречающиеся в соединениях лучшей категории |
| species | соединения лучшей категории, лежащие внутри most preferred |

Класс попадает в уровень, только если его содержит класс родительского уровня (`variants.class_subsumes`); переменная без подходящего класса наследует классы родителя; уровень, который ничего не сужает, выбрасывается (info `SAR_TIER_EMPTY`).

```python
class SarConfig(BaseModel): preferred_min_n=3, preferred_min_rate=0.5, more_preferred_min_n=2, more_preferred_min_rate=0.7,
                            n_active_categories=1, max_species=10
def category_order(bins, assay_id=None, *, measure="IC50") -> list[str]          # лучшие первыми; ValueError если бинов нет
def categories_from_binning(binning, assay_id) -> dict[compound_id, category]    # из bio.binning.BinningResult (duck typing)
def class_stats(table, specs: {level: MarkushSpec}, activity, order, config=None, values_nM=None) -> list[ClassStat]
def sar_table(stats) -> DataFrame   # variable, level, class, n_examples, n_with_data, n_active, active_rate, best_compound, best_category, compounds
def build_ladder(table, specs | VariantSet, activity, order, config=None, *, base="broad", values_nM=None) -> (ClaimLadder, list[ClassStat])
def find_inactive_in_scope(table, spec, activity, order) -> list[InactiveFinding]
def render_dependent_claims(ladder, *, parent=1, start=2) -> list[models.Claim]
def render_claims_text(claims) -> str
def render_embodiments(ladder) -> list[str]        # 'In some preferred embodiments, R3 is halo.'
def build_sar(table, specs, activity, order, config=None, *, base="broad", values_nM=None, parent_claim=1, start_claim=2) -> SarResult
```
- `ClassStat(variable, level, cls, compound_ids, n_examples, n_with_data, n_active, active_rate, best_compound, best_category)`, `.label`
- `Tier(name, restrictions {var: [SubstituentClass]} — только то, что сужено, effective — все переменные, species, evidence {var: ['halo: 5/10 active (50%)']})`
- `ClaimLadder(base, tiers, issues)`: `.tier(name)`, `.class_tiers()`, `.is_nested() -> list[str]` (пусто = ок), `.to_narrowings() -> list[render.sections.Narrowing]` — цепочка для `SectionContext.narrowings` (B3 сам пишет зависимые пункты и проверяет вложенность).
- `InactiveFinding(compound_id, category, candidates: [InactiveCandidate(variable, group, is_hydrogen, n_with_group, n_worst_with_group, worst_rate)], confidence 'medium'|'low')`, `.variable`, `.group`, `.sentence()`. «Виновник» = переменная, чья группа чаще всего встречается в худшей категории среди примеров с той же группой (при равенстве — более редкая группа); `low`, если первые два кандидата равны.
- `SarResult(table, stats, ladder, inactive_in_scope, claims, embodiments, issues)`.
- Issues: `SAR_NO_ACTIVITY`, `SAR_UNKNOWN_CATEGORY`, `SAR_UNSUPPORTED_CLASS`, `INACTIVE_IN_SCOPE` (warning); `SAR_TIER_EMPTY`, `SAR_SPECIES_TRUNCATED`, `SAR_SPECIES_OUTSIDE_TIER` (info); `SAR_NOT_NESTED` (error, не должен возникать).

Пример:
```python
from patentgen.scope import sar
bins = parse_bins_spec("A: <50; B: 50-1000; C: 1000-10000; D: >=10000", "usp1_ic50")
act = sar.categories_from_binning(bin_results(results, bins), "usp1_ic50")
out = sar.build_sar(table, vr.build_variants(table), act, sar.category_order(bins))
print(out.table); print(sar.render_claims_text(out.claims))
ctx = sec.SectionContext(spec=vs.specs["broad"], ..., narrowings=out.ladder.to_narrowings())
```

Known limitations: (1) одна лестница на один ассай; несколько ассаев — несколько вызовов; (2) «активный» = лучшая категория (или `n_active_categories` лучших), числовые значения используются только для порядка внутри категории; (3) статистика по примерам, а не модель SAR: при 1-2 примерах на класс уровни preferred/more preferred обычно пусты; (4) качество лестницы ограничено разложением B1: на set01 ядро даёт одну переменную R1 (весь бицикл), поэтому most preferred = три конкретные группы; (5) `inactive in scope` указывает на группу статистически, при одном примере на группу уверенность низкая.


## validate/redteam.py (K5, готово)
Last updated: 2026-12-01, task K5 (роль C). Status: done. Не зависит от A5 (`validate/__init__.py` не трогает). **Это помощник для составления, а не юридическая оценка** (`DISCLAIMER` выводится в каждом отчёте).

Отчёт «Examiner Objections»: 7 детерминированных детекторов, у каждой находки severity (`high`/`medium`/`low`), место (`claim 1, R2`, `claims 1, 3`, `EXAMPLES, compound {{cmpd:x}}`), доказательство с числами, предложение правки.

| # | detector | что ловит | severity |
|---|---|---|---|
| 1 | `UNSUPPORTED_CLASS` | класс в п. 1 без единого примера | high |
| 2 | `UNDEFINED_TERM` | расплывчатый термин (`VAGUE_TERMS`: optionally substituted, about, heteroaryl, effective amount, ...) не в глоссарии и не определён в тексте (`"X" means ...`) | medium (в пунктах) / low (только в разделах) |
| 3 | `NARROW_SIZE_SUPPORT` | диапазон C1-6 (цепочечные классы с закрытым диапазоном) покрыт примерами меньше чем на `min_size_support` = 50 % | medium |
| 4 | `BROADER_THAN_VARIANT` | п. 1 шире выбранного варианта Маркуша (`class_subsumes`) | high |
| 5 | `NOT_NARROWING` | зависимый пункт не сужает родителя: точно по `restrictions`, иначе по тексту `wherein`; дубликаты пунктов | high (расширяет) / medium |
| 6 | `INACTIVE_IN_SCOPE` | пример худшей категории внутри п. 1 (из K4) | medium |
| 7 | `EXAMPLE_WITHOUT_ASSAY` | пример без результата ассая (ND не считается) | low |

```python
@dataclass RedTeamInput(claims, spec: mk.MarkushSpec, table: vr.RGroupTable | None = None, selected: mk.MarkushSpec | None = None,
                        glossary: {term: definition} = {}, sections: {name: text} = {},
                        restrictions: {claim_no: {var: [SubstituentClass]}} = {}, inactive: [sar.InactiveFinding] | None = None,
                        results: [AssayResult] | None = None, compound_ids: [str] | None = None)
class RedTeamConfig(BaseModel): min_size_support=0.5, min_size_range=3, vague_terms=VAGUE_TERMS, check_text_sections=True
@dataclass Finding(detector, severity, location, objection, evidence, suggestion, numbers: dict, refs, rephrased=None); .title
@dataclass RedTeamReport(findings, skipped, issues); .by_detector(name), .counts()
def run_redteam(inp, config=None) -> RedTeamReport          # не бросает; упавший детектор -> skipped + REDTEAM_DETECTOR_FAILED
def detect_unsupported_classes / detect_undefined_terms / detect_narrow_size_support / detect_broader_than_variant /
    detect_not_narrowing / detect_inactive_in_scope / detect_examples_without_assay (inp[, config]) -> list[Finding]
def restrictions_from_ladder(ladder, *, start=2) -> {claim_no: restrictions}   # для пунктов из scope.sar
def rephrase(report, client=None) -> RedTeamReport   # LLM только перефразирует; принимается, если check_preserved пуст
def to_markdown(report, *, render=None) -> str        # render: функция подстановки плейсхолдеров (нумерация реестра)
def add_docx_section(doc, report, *, render=None, heading_level=1)   # приложение в открытый python-docx Document
def write_docx(report, path, *, render=None)
def to_issues(report) -> list[ValidationIssue]        # коды REDTEAM_<DETECTOR>; high->error, medium->warning, low->info
```
Детектор пропускается (и попадает в `report.skipped`), если для него нет входа: нет `table` -> 1 и 3, нет `selected` -> 4, `inactive is None` -> 6, `results is None` -> 7.

Пример:
```python
from patentgen.validate import redteam as rt
inp = rt.RedTeamInput(claims=bundle.claims.claims, spec=vs.specs["broad"], table=table, selected=vs.specs["medium"],
                      sections=bundle.sections, restrictions=rt.restrictions_from_ladder(sar_out.ladder),
                      inactive=sar_out.inactive_in_scope, results=results)
rep = rt.run_redteam(inp)
md = rt.to_markdown(rep, render=lambda t: render_placeholders(t, reg.numbering).text)
rt.add_docx_section(doc, rep)          # или rt.write_docx(rep, "objections.docx")
```

Known limitations: (1) текстовая проверка детектора 5 понимает только шаблон `The compound of claim N, wherein R2 is ...` (как пишут B3 и K4); для точной проверки передавайте `restrictions`; (2) детектор 3 смотрит только цепочечные классы с закрытым диапазоном по числу атомов C (alkyl, alkoxy, ...); размер колец (5-10 membered) не проверяется; (3) список расплывчатых терминов фиксированный, настраивается через `RedTeamConfig.vague_terms`; (4) `docx_export.export_docx` пока не вызывает `add_docx_section` сам: приложение добавляется в пайплайне J1 (или в отдельный файл через `write_docx`).

## validate/__init__.py (A5, готово)
Last updated: 2026-12-01, task A5 (роль A). Status: done. Валидатор согласованности черновика с его же данными. Только предупреждает, никогда не бросает. Текст проверяется **до** рендера (с `{{cmpd:ID}}`).

```python
from patentgen import validate
issues = validate.run_all(draft, registry=None, sources=(), *, spec=None) -> list[ValidationIssue]
validate.to_markdown(issues, title="Validation report") -> str          # группировка error / warning / info
validate.check_coverage(draft, spec) / check_numbering(draft) / check_examples_data(draft) / check_claim_refs(draft, spec)
validate.check_definitions(draft, spec) / check_numbers(draft, sources, spec=None) / check_placeholders(draft) / check_citations(draft, sources)
```
- `draft`: `PatentDraft` после `sections.store_in_draft` (нужны `compounds` с `patent_number`, `syntheses`, `results` после `Registry.attach`, `activity_bins`, `claims`, `sections`). Если `draft.compounds` пуст, берутся `registry.compounds`.
- `spec`: `markush.core.MarkushSpec` выбранного варианта (`vs.specs["medium"]`). Без него проверки 1 и 5 пропускаются (info `V0_SKIPPED`), проверка 4 смотрит только ссылки на соединения.
- `sources`: дополнительные сырые тексты входов (например, background), к текстам синтеза/протоколов, значениям результатов и бинам из `draft`.

| # | проверка | коды | severity |
|---|---|---|---|
| 1 | каждое соединение покрыто Маркушем (`markush.core.covers`) | `V1_NOT_COVERED`, `V1_BAD_STRUCTURE` | error / warning |
| 2 | номера 1..N без дыр и повторов; нет `{{cmpd:}}`/`{{structure:}}` на несуществующие соединения | `V2_UNNUMBERED`, `V2_DUPLICATE_NUMBER`, `V2_NUMBERING_GAP`, `V2_DANGLING_REF` | error |
| 3 | у каждого примера есть синтез и результат ассая (строка `ND` = явная пометка «нет данных») | `V3_NO_SYNTHESIS`, `V3_NO_ASSAY` | warning |
| 4 | пункты ссылаются только на существующие переменные и соединения (`sections.check_claims`) | `CLAIM_*` | error |
| 5 | строки определений в DETAILED DESCRIPTION равны `sections.variable_definitions(spec)` | `V5_DEFINITION_MISSING`, `V5_DEFINITION_EXTRA` | error |
| 6 | каждое отдельно стоящее число в тексте есть в исходных данных (не считаются: плейсхолдеры, `C1-6`, `R1`, номера пунктов, заголовки, номера таблиц) | `V6_NUMBER_NOT_IN_SOURCE` | warning |
| 7 | нет остатков шаблона: неизвестные `{{...}}`, `{name}`, `[INSERT ...]`, TODO/TBD/XXX | `V7_PLACEHOLDER` | error |
| 8 | ссылки на литературу (`X et al.`, `WO 2023/083285`, DOI, PMID, J. Med. Chem.) есть во входах | `V8_CITATION_NOT_IN_INPUTS` | error |

Пример:
```python
from patentgen import validate
draft.issues = [*draft.issues, *validate.run_all(draft, reg, spec=vs.specs["medium"])]
Path("validation.md").write_text(validate.to_markdown(draft.issues))
```
Known limitations: (1) проверка 6 сравнивает числа как значения (151.10 = 151.1) по всему корпусу источников, а не по конкретному месту; (2) проверка 8 ищет цитаты по шаблонам, свободный стиль ссылок может пройти мимо; (3) HTML-отчёта нет, только markdown.

## render/provenance.py (K6a, готово)
Last updated: 2026-12-01, task K6a (роль A). Status: done. B4 (`docx_export.py`) не меняется: готовый DOCX переоткрывается.
```python
from patentgen.render.provenance import trace_rows, add_traceability
rows = trace_rows(draft) -> list[TraceRow(compound_id | None, statement, source: Source)]; TraceRow.where() -> "file, location"
add_traceability(docx_path, draft, registry=None, *, comments=True) -> Path   # сохраняет на месте
```
- Строки: процедура синтеза, выход, каждый найденный [M+H]+, каждый результат ассая (`usp1_ic50: 23 nM (category A)`, `ND`), каждый протокол. Источник = `Source` из ингеста (файл + ячейка/блок).
- Приложение «Traceability appendix» в конце DOCX: таблица `Compound No. | Statement | Source` (номер из `registry.numbering`).
- Word-комментарии `Source: file, location` на каждом значении в таблицах активности (`ACTIVITY_HEADER`, python-docx >= 1.2; на старой версии пропускаются).
- Для J1: `add_traceability(export_docx(draft, reg, out), draft, reg)`.

Known limitations: комментарии привязываются к таблицам активности по порядку (как их пишет `_add_activity_tables`); если B4 поменяет шапку таблицы, комментарии молча не ставятся.

## registry/names.py: проверенные названия (K6b, готово)
Last updated: 2026-12-01, task K6b (роль A). Status: done. Java + py2opsin в Docker-образе есть.
```python
verified_name(smiles, client: LLMClient, converter=None) -> (name | None, reason | None)
name_compounds(compounds, client, converter=None) -> (compounds, issues)   # только соединениям без names
```
LLM предлагает IUPAC-название, OPSIN превращает его обратно в структуру; название принимается, только если InChIKey (родительского фрагмента) совпал. Иначе название пустое + warning `name_not_verified`. Без Java/OPSIN и без своего `converter`: шаг пропускается, info `names_skipped_no_opsin`. Кэш: ответы LLM в `.cache` (`LLMClient`), OPSIN в `OpsinConverter`.

## tools/benchmark.py (K7, готово)
Last updated: 2026-12-02, task K7 (роль A; реальные данные — роль C). Status: done (без LLM-базовой линии в облаке: ключа нет).
```bash
python tools/benchmark.py [--llm] [--out benchmark]     # results.md, results.json, results.png
```
Прогоняет ingest -> registry -> binning -> Маркуш (3 варианта) -> sections -> A5 на set01/set02 (clean, messy и messy с `accept_candidates`) и сравнивает с золотом: `gold/mapping.json` + `gold/activity_classes.json` (set01), `activity_reference.csv` (set02). Метрики: `structures_found`, `link_accuracy`, `numbering_gapless`, `activity_accuracy` (set01: категория по золотым бинам; set02: IC50 в пределах 1 %), `coverage_<variant>`, `holdout_<variant>` (если есть K3 `scope.holdout.holdout_coverage(mols, ids) -> DataFrame[variant x mean_coverage]`, иначе n/a), `val_errors`/`val_warnings` (A5). Базовая линия `--llm`: один промпт со всеми входами, без реестра и валидации, оценивается по `activity_accuracy` по коду соединения. Пишутся только измеренные числа. Последний прогон лежит в `docs/benchmark/` (сводка на русском — `docs/benchmark/README.md`).

2026-12-02: наборы подхватываются автоматически — любой каталог `data/set<NN>_*/{clean,messy}`; эталон это либо папка `gold/` (set01), либо `activity_reference.csv`. Новые флаги: `--sets set01,set03` (ограничить прогон), `--full` (ещё один настоящий `patentgen run --scope` на каждый набор; добавляет `seconds`, `n_claims`, `objections_<severity>`, `sar_tiers`, `scope_knee`, `docx_kb`; бины для value-наборов — тертили опубликованных значений этого же набора). Отчёт: строки — наборы, плюс сводка median/min-max по режимам подачи и `results_heatmap.png`.

## tools/build_real_sets.py (реальные данные, готово)
Last updated: 2026-12-02, роль C. Status: done.
```bash
python tools/build_real_sets.py --src <папка с CHEMBLxxxx_<Ki|EC50|IC50>.csv из molML/MoleculeACE> --out data [--n 24] [--start 3]
```
Делает из кураторских данных ChEMBL (MIT-бенчмарк MoleculeACE) наборы `data/set<NN>_chembl<id>_<type>/{clean,messy}` в том же формате, что set02: `inputs/structures.sdf`, `inputs/activity.csv`, `inputs/bio_protocols/assay_source.txt`, эталон `activity_reference.csv`. Серия выбирается как самая большая группа по каркасу Бемиса–Мурко, которую `markush.build_markush`/`covers` разбирает и покрывает; структуры и значения копируются как опубликованы. Так собраны set03–set14.

## tools/claims_vs_patent.py (сравнение с реальной формулой, готово)
Last updated: 2026-12-02, роль C. Status: done.
```bash
python tools/claims_vs_patent.py --report out/report.json --patent-text wo.txt [--coverage 1.00] [--out cmp.json]
```
`claim_blocks(text)` режет формулу патента на пункты, `variables(claim1)` достаёт переменные п.1, `terms_of(text)` — словарь классов заместителей. Выдаёт: `real_claims`/`gen_claims`, `real_variables`/`gen_variables`, `term_overlap` (доля терминов сгенерированного п.1, которые есть в настоящем п.1) и `terms_only_generated`. Текст патента в репозиторий не кладём, путь передаётся аргументом. Результат для set01: `docs/benchmark/claims_vs_patent_set01.json`.

## pipeline.py (J1, готово)
Last updated: 2026-12-01, task J1 (роль B). Status: done.
```python
from patentgen.pipeline import run, parse_bins, RunResult, summary_text
bins = parse_bins(["usp1_ic50=A: <50; B: 50-1000; C: 1000-10000; D: >=10000"])   # или путь к файлу с такими строками
res = run(input_dir, out_dir, *, bins=(), markush="medium", numbering="source", accept_suggestions=False,
          llm=None, sar_assay=None, target=None, disease=None, polish=False, scope=False,
          docx_name="draft.docx", title=None, no_markush=False, verbose=False, log=print) -> RunResult
```
`RunResult`: `draft: PatentDraft`, `registry`, `variants: VariantSet | None`, `variant: str`, `outputs: dict[str, Path]`, `report: dict`, `unmatched: int`, свойство `issues`.

Порядок: ingest (A2) → registry + numbering (A3) → binning (A4, если `bins`) → Маркуш и варианты (B1-B2) → SAR-лестница (K4, если `bins`) → названия через OPSIN (K6b, только при `llm`) → секции и пункты (B3) → `validate.run_all` (A5) → Examiner Objections (K5) → Scope Engine (K1-K3, при `scope=True`) → DOCX (B4) + Traceability (K6a). Валидаторы только предупреждают. Если Маркуш не строится (`ValueError`/`RuntimeError`), пишется `MARKUSH_FAILED` и DOCX всё равно собирается.

Ключи `outputs`: `activity`, `markush_comparison`, `sar_table`, `claims`, `examiner_objections`, `scope_slider`, `scope_curve`, `scope_map`, `holdout`, `docx`, `report`.

CLI (entry point `patentgen`, он же `docker/pipeline.py`):
```bash
patentgen run --input DIR --out out --bins "usp1_ic50=A: <50; B: 50-1000; C: >=1000" \
              --markush medium --target USP1 --disease cancer [--scope] [--llm --polish] [--no-markush]
```
`summary_text(res)` — экран итогов: соединения, очередь ручной проверки, покрытие по вариантам, счётчик замечаний, пути файлов.

Known limitations: (1) `--polish` требует `--llm`; без ключей LLM шаг молча не выполняется (цепочка Claude → ChatGPT → Yandex, либо `LLM_*`); (2) ассаи для секций берутся из `--bins` (label = id ассая), отдельных подписей пока нет; (3) при `--no-markush` нет пунктов, SAR и red-team: DOCX содержит только данные и приложения.

## scope/{fragments,sampler,metrics,slider}.py (K1, готово)
Last updated: 2026-12-01, task K1 (роль B). Status: done. Метрики — внутренние эвристики, не юридическая оценка.
```python
from patentgen.scope import fragments as frg, sampler as sp, metrics as met, slider as sl
frg.library() -> {тип класса: (фрагменты '*...',)};  frg.fragments_for(cls, limit=None) -> list[str]
sp.observed_groups(table: RGroupTable) -> {переменная: ['*C(=O)N(C)C', '*[H]', ...]}
sp.sample_space(spec, n=3000, seed=0, *, max_attempts=None, observed=None) -> SampleResult(molecules, smiles, n_attempts, n_failed, choices, issues)
met.evaluate_scope(name, spec, table, *, n=500, seed=0, rules=None, examples=None, observed=None) -> ScopeMetrics
met.plausible_share(mols, baseline=None) -> float;  met.alerts(mol) -> set[str];  met.max_similarities(sampled, examples) -> list[float]
sl.build_steps(narrow, broad, rules=None, max_steps=8) -> (specs, labels)
sl.run_slider(variants: VariantSet, table, *, n=300, seed=0, rules=None, max_steps=8) -> SliderResult
sl.describe(res) -> str
```
`ScopeMetrics`: `log10_size`, `est_size` (оценка B2), `n_sampled`, `plausible_share` (санитизация + PAINS/Brenk, алерты самих примеров не считаются), `median_similarity` (медиана максимального Tanimoto Morgan r=2/2048 до примеров), `far_zone_share` (доля ниже `FAR_ZONE_THRESHOLD = 0.35`), `support_share`, `example_coverage`, `sampled_smiles`, `similarities`, `issues`; `.row()` — строка таблицы.
`SliderResult`: `table` (DataFrame, индекс `step`, колонка `generalized`), `specs`, `metrics`, `knee` (индекс шага с максимальным приростом log10 размера на единицу прироста «далёкой зоны»), `issues`, `knee_step`.

Сэмплирование детерминировано при фиксированном `seed`: фрагмент на каждую переменную, `Chem.molzip`, санитизация, дедупликация по InChIKey. Словарь фрагментов = библиотека по типам классов + наблюдаемые группы примеров (`observed`), иначе большие классы вроде `C17-21 heteroaryl` нечем сэмплировать.

Known limitations: (1) сэмплирование равномерно по спискам фрагментов, это не химически взвешенный перебор пространства; абсолютные числа сравнимы только между вариантами одной серии; (2) библиотека фрагментов небольшая и ручная, «широкие» классы представлены лишь частично; (3) на сериях с большим общим ядром `far_zone_share` может быть 0 при любом варианте: отпечаток определяется ядром; (4) замыкания колец (`closures`) не сэмплируются; (5) `plausible_share` опирается на PAINS/Brenk, это грубый фильтр, а не оценка синтезируемости.

## scope/map.py (K2, готово) и scope/holdout.py (K3, готово)
Last updated: 2026-12-01, tasks K2/K3 (роль B). Status: done. Нужны `matplotlib` и `scikit-learn` (экстра `dev`).
```python
from patentgen.scope import map as smap, holdout as ho
smap.categories_from_binning(binning, bins=(), assay=None) -> {compound_id: 'A'}
smap.plot_scope_map(example_smiles, sampled_smiles, categories, out_png, *, ids=None, title=..., max_sampled=2000) -> Path
smap.plot_scope_curve(slider_result, out_png, title=...) -> Path
smap.add_docx_figures(doc, scope_map, scope_curve, *, holdout_text=None, slider_text=None, heading_level=1) -> None
ho.run_holdout(table, *, n_splits=5, rules=None) -> HoldoutResult(table, per_fold, text, issues)
ho.folds(ids, n_splits=5) -> list[list[str]]        # leave-one-out при <= 40 соединениях
ho.holdout_coverage(mols, ids=None, *, n_splits=5) -> DataFrame[variant x mean_coverage]   # для K7
```
Карта: PCA (2 компоненты) по Morgan-отпечаткам; примеры — крупные маркеры по категориям активности, сэмплы — мелкие точки, цвет = `1 - max Tanimoto` до ближайшего примера. Кривая: `log10_size` против `far_zone_share` по шагам слайдера, колено обведено. PNG 300 dpi, подпись-дисклеймер на рисунке.
`HoldoutResult.table`: индекс `narrow/medium/broad`, колонки `mean_coverage`, `min_coverage`, `n_folds`, `n_held_out`; `text` — абзац по шаблону (без LLM) с пометкой, что это внутренняя эвристика. Issues: `HOLDOUT_TOO_FEW`, `HOLDOUT_FOLD_FAILED`, `HOLDOUT_NOT_ORDERED`.

Known limitations: (1) фолды детерминированы порядком ввода, без стратификации по активности; (2) при leave-one-out `min_coverage` почти всегда 0 (одно соединение в фолде) — смотреть на среднее; (3) PCA на бинарных отпечатках объясняет мало дисперсии (обычно 10-20 %), карта — качественная картинка, а не метрика.

## ui/app.py (B5, готово)
Last updated: 2026-12-01, task B5 (роль B). Status: done (минимальный интерфейс).
```bash
streamlit run src/patentgen/ui/app.py
```
Сайдбар: демо-набор или загрузка файлов, бины активности, вариант для пункта 1, нумерация, target/disease, галочки «Scope Engine» и «принимать однозначные подсказки реестра», кнопка Run. Вкладки: Data (соединения + очередь ручной проверки), Activity, Markush (сравнение вариантов, резюме, ядро, глоссарий), Sections (секции и пункты), Validation (замечания A5 + Examiner Objections), Scope (карта, кривая, holdout), Export (скачивание DOCX и всех CSV). Состояние — один `RunResult` в `st.session_state`; вся логика в `pipeline.run`, в UI вычислений нет.

Known limitations: (1) правка секций и ручное связывание соединений пока не поддержаны (только просмотр и повторный прогон с другими параметрами); (2) загруженные файлы и выход кладутся во временные папки, проект не сохраняется; (3) интерфейс не тестируется автотестами, кроме проверки, что модуль компилируется.
