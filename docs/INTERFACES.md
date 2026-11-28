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
- строки 4, 6, 12 таблицы 2 содержат одно значение без указания колонки: ячейки пустые (см. `gold/qa_report.json`).

## models.py

Last updated: 2026-11-28, task A0, commit see git log

Status: done. All models are pydantic v2, `extra='forbid'`, `validate_assignment=True`. Import: `from patentgen.models import Compound, ...`

- `Source(file: str, location: str | None = None)` - where a fact came from (file + location); every fact-bearing record carries one
- `Compound(id: str, smiles: str | None = None, inchikey: str | None = None, source_codes: list[str] = [], names: list[str] = [], patent_number: int | None = None)` - one compound; `id` is internal, `patent_number` (>=1) is set only at final render
- `SynthesisRecord(compound_id: str, text: str, yield_pct: float | None = None, analytics: dict[str, typing.Any] = {}, source: Source)` - synthesis text of one compound; `yield_pct` in 0..100 or None
- `AssayProtocol(id: str, name: str, text: str, units: str | None = None, source: Source)` - assay description
- `AssayResult(compound_id: str, assay_id: str, value: float | None = None, unit: str | None = None, relation: Literal['=', '<', '>'] = '=', n_replicates: int | None = None, source: Source)` - one measured value; value None = missing (warn elsewhere); relation in '=','<','>'
- `ActivityBin(label: str, min: float | None = None, max: float | None = None, unit: str = 'nM', assay_id: str)` - activity category; min/max None = open end; raises ValueError if min > max
- `SubstituentClass(name: str, smarts: str, description: str | None = None)` - named substituent class defined by SMARTS
- `Variable(name: str, classes: list[str] = [], allowed_atoms: list[str] = [], description: str | None = None)` - Markush variable with allowed classes/atoms
- `RingClosureRule(variables: list[str], ring_sizes: list[int] = [], ring_types: list[str] = [], description: str | None = None)` - rule that variables may close a ring
- `MarkushSpec(core_smarts: str, variables: list[patentgen.models.Variable] = [], classes: list[patentgen.models.SubstituentClass] = [], ring_closures: list[patentgen.models.RingClosureRule] = [])` - core SMARTS + variables + classes + ring closures
- `MarkushVariant(name: str, spec: MarkushSpec, metrics: dict[str, float] = {})` - named spec variant with metrics (coverage, ...)
- `Claim(number: int, text: str, depends_on: list[int] = [])` - claim; depends_on may reference only earlier claims (ValueError otherwise)
- `ValidationIssue(severity: Literal['info', 'warning', 'error'], code: str, message: str, refs: list[str] = [])` - validator finding; severity in 'info','warning','error'
- `PatentDraft(title: str = '', compounds: list[patentgen.models.Compound] = [], syntheses: list[patentgen.models.SynthesisRecord] = [], protocols: list[patentgen.models.AssayProtocol] = [], results: list[patentgen.models.AssayResult] = [], activity_bins: list[patentgen.models.ActivityBin] = [], markush: patentgen.models.MarkushSpec | None = None, variants: list[patentgen.models.MarkushVariant] = [], claims: list[patentgen.models.Claim] = [], sections: dict[str, str] = {}, issues: list[patentgen.models.ValidationIssue] = [])` - whole draft container (text uses {{cmpd:ID}} placeholders)

Example:
```python
from patentgen.models import Compound, AssayResult, Source
c = Compound(id='c1', smiles=None, source_codes=['ISM-1'])
r = AssayResult(compound_id='c1', assay_id='usp1', value=18.7, unit='nM', source=Source(file='x.csv', location='row 2'))
```

Known limitations: SubstituentClass/Variable/RingClosureRule fields are a first guess (spec gave only names); B-side may extend them. Private base `_Base` is not API.

## llm.py

Last updated: 2026-11-28, task A0, commit see git log

Status: done. Env: `LLM_BASE_URL`, `LLM_API_KEY`, `LLM_MODEL`. temperature 0. Cache: `.cache/<sha256(model, system, prompt, schema)>.json`; only validated replies are cached.

- `complete_json(prompt: 'str', schema: 'dict[str, Any] | type[BaseModel]', system: 'str | None' = None, client: 'LLMClient | None' = None) -> 'Any'`
- `complete_text(prompt: 'str', system: 'str | None' = None, client: 'LLMClient | None' = None) -> 'str'`
- `client_from_env(cache_dir: 'str | Path' = '.cache') -> 'LLMClient'`
- `class LLMClient(provider: 'Provider', model: 'str', cache_dir: 'str | Path' = '.cache') -> 'None'`
  - `LLMClient.complete_json(prompt: 'str', schema: 'dict[str, Any] | type[BaseModel]', system: 'str | None' = None) -> 'Any'`
  - `LLMClient.complete_text(prompt: 'str', system: 'str | None' = None) -> 'str'`
- `class FakeProvider(responses: 'list[str] | Callable[[list[Message]], str]') -> 'None'`
  - `FakeProvider.chat(messages: 'list[Message]', model: 'str', temperature: 'float') -> 'str'`
- `class HttpProvider(base_url: 'str', api_key: 'str', timeout: 'float' = 120.0) -> 'None'`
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
