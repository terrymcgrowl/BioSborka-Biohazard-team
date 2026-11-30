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

Last updated: 2026-11-28, task A0, commit see git log

Status: done. Env: `LLM_BASE_URL`, `LLM_API_KEY`, `LLM_MODEL`; optional `LLM_PROJECT` or `YANDEX_FOLDER_ID` (sent as `OpenAI-Project` header). Reasoning blocks `<think>...</think>` are stripped before JSON parsing; an empty reply raises `LLMError`. temperature 0. Cache: `.cache/<sha256(model, system, prompt, schema)>.json`; only validated replies are cached.

- `complete_json(prompt: 'str', schema: 'dict[str, Any] | type[BaseModel]', system: 'str | None' = None, client: 'LLMClient | None' = None) -> 'Any'`
- `complete_text(prompt: 'str', system: 'str | None' = None, client: 'LLMClient | None' = None) -> 'str'`
- `client_from_env(cache_dir: 'str | Path' = '.cache') -> 'LLMClient'`
- `class LLMClient(provider: 'Provider', model: 'str', cache_dir: 'str | Path' = '.cache') -> 'None'`
  - `LLMClient.complete_json(prompt: 'str', schema: 'dict[str, Any] | type[BaseModel]', system: 'str | None' = None) -> 'Any'`
  - `LLMClient.complete_text(prompt: 'str', system: 'str | None' = None) -> 'str'`
- `class FakeProvider(responses: 'list[str] | Callable[[list[Message]], str]') -> 'None'`
  - `FakeProvider.chat(messages: 'list[Message]', model: 'str', temperature: 'float') -> 'str'`
- `class HttpProvider(base_url: 'str', api_key: 'str', timeout: 'float' = 120.0, extra_headers: 'dict[str, str] | None' = None) -> 'None'`
  - `HttpProvider.chat(messages: 'list[Message]', model: 'str', temperature: 'float') -> 'str'`
- `LLMError(RuntimeError)`, `Provider` (Protocol: `chat(messages, model, temperature) -> str`), `MAX_RETRIES = 3`

Behaviour: `complete_json` accepts a JSON-schema dict (returns dict) or a pydantic class (returns instance). Invalid JSON/schema -> up to 3 retries (4 calls max), the bad reply and the validation error are fed back; then `LLMError`. Missing env vars -> `LLMError`. Errors never contain the API key.

Example:
```python
from patentgen.llm import LLMClient, FakeProvider, complete_json
c = LLMClient(FakeProvider(['{"n": 1}']), model='m', cache_dir='/tmp/c')
complete_json('give n', {'type':'object','properties':{'n':{'type':'integer'}},'required':['n']}, client=c)  # {'n': 1}
```

Known limitations: stdlib HTTP only (no streaming, no backoff on 429); no cache expiry (delete `.cache/` to refresh). Python 3.11+ required by pyproject (tested on 3.12).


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
