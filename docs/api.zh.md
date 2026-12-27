# gseek API 参考

[English](https://indexofire.github.io/gseek/api/) | **简体中文**

> 版本：0.10.8<br>
> Python：>=3.12<br>
> 源码基准：`src/gseek/`<br>
> 新用户请先读 [Quickstart](quickstart.zh.md)。

## 0. 当前状态

M0 基座与 M1–M4 适配器已实现，共 15 个内置后端，并包含进程内 `ispcr`、`pairwise` 与 `testing` 工具。

| 后端 | 输入 | 索引 | 操作 |
| --- | --- | --- | --- |
| `blast` | FASTA | target | 比对（DNA/蛋白任务） |
| `minimap2` | FASTA / FASTQ / paired | target | 比对 |
| `kma` | FASTA / FASTQ / paired | target | 比对 |
| `mummer` | FASTA | 无 | 比对（MUMmer 4） |
| `bwa` | FASTA / FASTQ / paired | target | 比对（SAM） |
| `bwa-mem2` | FASTA / FASTQ / paired | target | 比对（SAM） |
| `bowtie2` | FASTA / FASTQ / paired | target | 比对（SAM） |
| `strobealign` | FASTA / FASTQ / paired | target（可选） | 比对（SAM） |
| `minibwa` | FASTA / FASTQ / paired | target | 比对（SAM） |
| `diamond` | FASTA | target | 比对（outfmt 6） |
| `fastani` | FASTA / FASTQ | 无 | ANI 距离 |
| `mash` | FASTA / FASTQ | sketch | 距离 / screen |
| `sourmash` | FASTA / FASTQ | sketch | search / gather |
| `skani` | FASTA | sketch | ANI 距离 |
| `sylph` | FASTQ / paired | 无（外部数据库） | ANI / containment 距离 |

下文所有符号都可以从顶层包导入：

```python
import gseek

gseek.__version__        # "0.10.8"
gseek.ALIGNMENT_SCHEMA   # "gseek.alignment/1"
gseek.DISTANCE_SCHEMA    # "gseek.distance/1"
gseek.RUN_SCHEMA         # "gseek.run/1"
gseek.INDEX_SCHEMA       # "gseek.index/1"
```

## 1. 核心概念

### 1.1 一次运行

![gseek 运行流水线](assets/diagrams/run-pipeline.zh.png)

适配器只规划 argv、解析输出；`gseek.execution` 是唯一启动子进程的层。Runner
负责编排与 provenance。

### 1.2 坐标

所有坐标都是**基于正向序列的 0-based half-open**。方向单独存放在 `strand`
（`+` / `-`）中。适配器不得输出 1-based inclusive 坐标。

### 1.3 Identity 与 coverage

`identity` 是 `[0, 100]` 的百分比；coverage 是 `[0, 1]` 的比例。把来源保存在
`tags`（例如 `identity_method`）中，尤其是工具使用非直观公式计算 identity 时。

### 1.4 无损 records

归并是显式视图（`best_per_query_target`、`primary_only`、`best_per_query`），
不是对 `records` 的修改。消费者始终可以查看原始行。

### 1.5 稳定顺序

`AlignmentResult` 与 `DistanceResult` 按稳定 key 确定性排序。不要依赖工具的
输出顺序。

## 2. 公共 API

### 2.1 `gseek.align`

```python
gseek.align(
    *,
    query: Path | str | Sequence[Path | str],
    target: Path | str | Sequence[Path | str],
    backend: str | None = None,
    adapter: AlignmentAdapter | None = None,
    query_kind: InputKind | str | None = None,
    paired: bool = False,
    params: Mapping[str, JsonValue] | None = None,
    preset: str | None = None,
    threads: int = 1,
    timeout_s: float | None = None,
    index: IndexPolicy | str = IndexPolicy.AUTO,
    target_filter: Iterable[str] | None = None,
    work_dir: Path | str | None = None,
    keep_work: bool = False,
    manifest: Path | str | None = None,
    record_manifest: bool = True,
    resolver: ToolResolver | None = None,
    executor: Executor | None = None,
    store: IndexStore | None = None,
    query_refs: Sequence[InputRef] | None = None,
    target_refs: Sequence[InputRef] | None = None,
    sort_records: bool = True,
    verify_inputs: bool = False,
) -> AlignmentResult
```

| 参数 | 含义 |
| --- | --- |
| `query` | 一个文件；`paired=True` 时两个文件 |
| `target` | 一个或多个 target FASTA |
| `backend` | 已注册的适配器名；与 `adapter` 互斥 |
| `adapter` | 显式适配器实例（插件/测试） |
| `query_kind` | 覆盖 `"fasta"` / `"fastq"`；默认自动检测 |
| `paired` | 把两个 query 路径视为双端 |
| `params` | 适配器特定参数 |
| `preset` | `params["preset"]` 的简写 |
| `threads` | 工具线程数；会记录，但不参与 recipe hash |
| `timeout_s` | 单条命令超时 |
| `index` | `auto` / `reuse` / `rebuild` / `none` |
| `target_filter` | 传给适配器的可选 target ID |
| `work_dir` | 临时 workspace 的父目录 |
| `keep_work` | 保留 workspace 以便调试 |
| `manifest` | 写出 `gseek.run/1` manifest |
| `record_manifest` | 为 `False` 时跳过 manifest/结果哈希，适合低延迟调用方 |
| `resolver` / `executor` / `store` | 注入自定义基础设施 |
| `query_refs` / `target_refs` | 预计算的 `InputRef` 元组（来自 `gseek.provenance.input_refs`），跳过重复哈希；长度必须与路径参数一致。适合一个 target 跑多个 query。 |
| `sort_records` | `False` 保留 parser 顺序，适合立刻自行排序/聚合的消费者；默认 canonical 排序不变。 |
| `verify_inputs` | 工具结束后重新哈希 query/target refs，运行期间输入变化则失败；默认关闭（会使输入 I/O 翻倍）。 |

如果 `backend` 与 `adapter` 都省略，gseek 会按输入/输出/paired 能力筛选已注册
适配器。必须恰好剩一个候选；零个或多个候选都会抛 `ConfigError`，而不是猜测。

常见错误：`ConfigError`、`UnsupportedFeatureError`、`ToolNotFoundError`、
`ToolVersionError`、`ExecutionError`、`ParseError`、`IndexBuildError`。

后端说明：

| 后端 | 说明 |
| --- | --- |
| `blast` | DNA/蛋白任务；FASTA；无 `preset`；`index=none` 使用 `-subject` |
| `minimap2` | 需要 preset；FASTA/FASTQ；支持 paired；默认只保留 primary |
| `kma` | 需要 target 索引；无坐标；仅 FASTQ 有 depth |
| `mummer` | 仅 FASTA；MUMmer 4.x；无持久索引 |
| `bwa` | 需要 target 索引；SAM/CIGAR；默认跳过 secondary |
| `bwa-mem2` | BWA-MEM2 变体（CLI/SAM 面相同，独立索引命名空间）；需要 target 索引；支持双端；默认跳过 secondary |
| `bowtie2` | 需要 target 索引；SAM；双端 `-1/-2`；支持 presets |
| `diamond` | DIAMOND 蛋白/DNA 搜索；FASTA；target 数据库；outfmt 6；blastp/blastx 任务 |
| `strobealign` | 短读段；SAM；默认即时索引，传入 `read_length` 时缓存 `.sti`；`profile="noisy"` 或 `read_length`；支持 `mcs`、`max_secondary`；默认跳过 secondary |
| `minibwa` | 需要可复用 FM-index（`.mbw` + `.l2b`）；SAM；支持双端；预设 `adap`/`sr`/`lr`；`eqx`、受限 secondary；默认仅 primary |
| `fastani` | alignment-free ANI；FASTA/FASTQ；无持久索引；只报告 ≥80% ANI 的配对；`-o` 必需 |
| `mash` | 默认 `dist`；read screening 用 `params={"mode":"screen"}` |
| `sourmash` | 每次调用一个 query 文件；`containment` 切换语义 |
| `skani` | 仅 FASTA；sketch 数据库；返回 ANI + aligned fraction |
| `sylph` | FASTQ（支持双端）；对 `.syldb`/`.syl2db` 外部数据库计算 ANI/containment；无索引 |

### 2.2 `gseek.iter_align`

```python
for record in gseek.iter_align(
    query=query,
    target=target,
    backend="blast",
    params={"db": "/path/to/owned/sequences"},
    index="none",
):
    process(record)
```

`iter_align` 是 `align` 的低内存兄弟：适配器解析出一条 `AlignmentRecord` 就立即
yield，不构建 `AlignmentResult`、stats 或 manifest。它接受相同的共享输入
（包括 `query_refs` / `target_refs`），但没有 `manifest` / `record_manifest` 参数。
提前关闭迭代器会释放子进程和 workspace。

默认情况下 `iter_align` 完全不对 query 做哈希，target 也只在 content-addressed
索引确实需要 key 时才哈希。自定义适配器如果要读取 `PlanContext.query_refs` /
`target_refs`，请显式传 `prepare_refs=True`。`verify_inputs=True` 会准备 refs
并在迭代结束后重新哈希。

### 2.3 `gseek.align_many`

```python
result = gseek.align_many(
    queries=["sample1.fa", "sample2.fa", "sample3.fa"],
    target=target,
    backend="blast",
    params={"db": "/path/to/owned/sequences"},
    index="none",
)
```

`align_many` 把多个单端 **FASTA** query 合并成一个临时 query，只运行一次后端，
再把每条记录的 query id 恢复为原始值。它摊销 target 哈希、索引加载、workspace
初始化和进程启动成本。返回普通的 `AlignmentResult`，但因为合并 query 是临时文件，
不写 manifest。传 `annotate_batch=True` 会给每条记录加 `batch_index` 标签，消费者
可据此把合并结果拆回输入文件。

逐文件消费者可以传 `compute_inputs=False` 跳过原始 query 文件的哈希（此时
`inputs` 为空），或传 `sort_records=False` 在自行排序/聚合时保留 parser 顺序；
也可以用 `query_refs` 传入预计算的 refs。FASTQ/双端批处理不在该 API 范围内，
请用逐文件 `align`/`iter_align`。

### 2.4 `gseek.distance`

```python
gseek.distance(
    *,
    query: Path | str | Sequence[Path | str],
    reference: Path | str | Sequence[Path | str],
    backend: str | None = None,
    adapter: DistanceAdapter | None = None,
    query_kind: InputKind | str | None = None,
    params: Mapping[str, JsonValue] | None = None,
    threads: int = 1,
    timeout_s: float | None = None,
    index: IndexPolicy | str = IndexPolicy.AUTO,
    external_reference: bool = False,
    external_sha256: str | None = None,
    external_size: int | None = None,
    work_dir: Path | str | None = None,
    keep_work: bool = False,
    manifest: Path | str | None = None,
    record_manifest: bool = True,
    verify_inputs: bool = False,
    resolver: ToolResolver | None = None,
    executor: Executor | None = None,
    store: IndexStore | None = None,
) -> DistanceResult
```

用于 mash、sourmash 与 skani；没有比对坐标。

`external_reference=True` 表示 `reference` 已经是构建产物而不是 FASTA：`.msh`、
`.sig`/`.zip`、sourmash rocksdb 目录或 skani database 目录。这种情况下 gseek
跳过 reference 索引，直接对产物做哈希（目录使用确定性 tree hash；拒绝符号链接）。
`verify_inputs=True` 可选地在工具结束后重新哈希 query/reference refs，检测运行期间
输入变化。

### 2.5 注册表查询

```python
gseek.backends() -> tuple[BackendSpec, ...]
gseek.find(
    *,
    input: InputKind | str | None = None,
    output: OutputKind | str | None = None,
    paired: bool | None = None,
    molecule: Molecule | str | None = None,
) -> tuple[BackendSpec, ...]
gseek.find_backends(...)  # alias
```

`BackendSpec.capabilities` 描述 `inputs`、`outputs`、`molecule`、`paired`、
`index_scope`、`streaming`、`threads`、`presets` 与 `deterministic`。

### 2.6 获取/注册适配器

```python
adapter = gseek.get_backend("minimap2")
result = gseek.align(
    adapter=adapter,
    query="sample.fna",
    target="alleles.fna",
    preset="asm5",
)

gseek.register_adapter(MyAdapter)
gseek.register_adapter(MyAdapter, replace=True)
```

`register_adapter` 接受类或实例；重名会抛 `ConfigError`，除非 `replace=True`。
插件也可以使用 `gseek.adapters` entry-point 组。

### 2.7 校验 manifest

```python
issues = gseek.verify("runs/sample.manifest.json")
for issue in issues:
    print(issue.severity, issue.code, issue.message)
```

`verify` 检查记录的文件大小/SHA-256，重算 `recipe_hash`，并拒绝缺少 input/target
的 manifest。`strict_paths=True` 把所有解析后的路径限制在 `base_dir` 内。它不会
重新探测工具或重跑。

### 2.8 回放

```python
from pathlib import Path
import gseek

result = gseek.replay(Path("runs/sample.manifest.json"), check=True)
print(result.matches, result.issues)
```

Replay 按 manifest 让适配器重新规划；绝不执行保存的 argv。`check=True` 要求
manifest 记录 `result_hash`，任何校验问题都会失败，并比较新的结果哈希。
`strict_paths=True` 把解析后的路径限制在 `base_dir` 内（默认为 manifest 的真实目录，与 `verify` 一致），但 replay 仍不是沙箱。

### 2.9 消费者切换：`gseek.compat`

```python
from gseek.compat import Engine

engine = Engine.from_env("GSPEC_ENGINE")  # legacy (default) | gseek | shadow

result = engine.run(
    legacy=run_legacy,
    gseek=run_gseek,
    compare=compare_results,  # optional; default ==
)
```

- `legacy`：只用旧实现；不导入 gseek 适配器。
- `gseek`：只用 gseek；异常向外传播。
- `shadow`：两边都跑并比较，返回 legacy；gseek/比较器失败时记录日志并回退到
  legacy。

调用方在把流式迭代器交给 `run` 之前，需要先物化（materialize）。

## 3. 结果模型

### 3.1 `AlignmentRecord`

关键字段：

```text
query_id, target_id
query_length, target_length
query_start, query_end, target_start, target_end
strand
identity, aligned_length, matches, mismatches,
gap_count, gap_openings
evalue, bit_score, mapq, depth, score
query_coverage, target_coverage
query_aligned, target_aligned, target_description
is_primary, is_supplementary
tags
```

`AlignmentRecord.stable_key` 定义确定性排序。

### 3.2 `AlignmentResult`

```text
backend, records, inputs, targets, params, stats
index (IndexRef | None), manifest (RunManifest | None)
warnings, errors, schema, sort_records
```

`sort_records=True` 是默认的 canonical 排序；`sort_records=False` 保留 parser
顺序，适合立刻自行排序/聚合的消费者，不影响独立规范化计算的 `result_hash`。

视图：

- `primary_only()` — primary 且非 supplementary 的 records。
- `best_per_query_target()` — 每个 query/target 按
  `(identity, aligned_length, query_coverage, target_coverage)` 取最佳行；
  平局保留第一行。
- `summarize_by_target()` — 聚合计数。
- 迭代/`len()` 作用于规范化、已排序的 records。

### 3.3 `DistanceRecord` / `DistanceResult`

字段：`query_id`、`reference_id`、`distance`、`pvalue`、`shared_hashes`、
`total_hashes`、`containment`、`jaccard`、`ani`、`aligned_fraction`、`tags`。

`DistanceResult` 包含 `backend`、`records`、`inputs`、`references`、`params`、
`stats`、`index`、`manifest`、`warnings`、`errors`、`schema`；提供
`best_per_query()`。

### 3.4 Provenance 引用

- `InputRef`：path、kind（`fasta`/`fastq`/`sketch`）、SHA-256、size。
- `ToolRef`：binary、path、version。
- `IndexRef`：key、adapter/version、entry、source hash、artifacts、params、
  cache-hit 标志、tool versions。
- `CommandRecord`：argv、cwd、exit code、duration、stdout/stderr 哈希。
- `RunManifest`：schema、run ID、时间戳、inputs、tools、index、commands、
  params、result hash、环境 allowlist、issues。

## 4. 适配器 API

### 4.1 协议

适配器实现：

```python
class MyAdapter:
    spec: BackendSpec

    def probe(self, resolver, *, strict=True): ...
    def plan_index(self, request: IndexRequest, ctx: PlanContext) -> IndexPlan: ...
    def plan_align(self, request: AlignRequest, index: IndexRef | None,
                   ctx: PlanContext) -> AlignPlan: ...
    def parse_align(self, ctx: ParseContext, lines: Iterable[str]) -> Iterable[AlignmentRecord]: ...
```

距离适配器使用 `DistanceRequest` / `DistancePlan` / `DistanceRecord`。适配器不得
直接调用 `subprocess`。

### 4.2 请求与上下文

`AlignRequest` 携带 query/target 路径、检测到的 kind、paired 标志、params、
threads、timeout、index policy、target filter 与 workspace policy。
`PlanContext` 携带 workspace、index 目录与环境。

### 4.3 能力声明

在 `BackendSpec` / `Capabilities` 中声明 inputs、outputs、molecule、paired
支持、index scope、streaming、threads、presets 与确定性。Runner 用这些信息做
自动适配器选择与校验。

### 4.4 最小适配器

```python
from gseek.adapter import BaseAdapter
from gseek.capabilities import BackendSpec, Capabilities, ToolRequirement
from gseek.execution import CommandPlan

class MyAdapter(BaseAdapter):
    spec = BackendSpec(
        name="myalign",
        family="myalign",
        summary="example aligner",
        capabilities=Capabilities(...),
        tools=(ToolRequirement(binary="myalign", role="aligner"),),
    )

    def plan_align(self, request, index, ctx):
        return AlignPlan(commands=(CommandPlan(argv=("myalign", ...)),))
```

使用 `@pytest.mark.integration`，二进制缺失时跳过。适配器测试必须覆盖命令规划、
golden 解析（正向/反向/gapped/空结果）、坐标归一化、identity/coverage 来源、
索引 key 与错误路径。

### 4.5 插件入口点

第三方适配器注册到 `gseek.adapters` entry-point 组；注册表会延迟导入它们。

## 5. 执行层

### 5.1 `CommandPlan`

命令计划由 argv 元组、label、cwd、环境覆盖、stdin、输出捕获模式与 timeout
组成。没有 shell 字符串。

### 5.2 `Executor`

职责：

- 解析二进制并以 argv 列表运行；
- 设置 `LC_ALL=C`、确定性环境与绝对路径；
- 执行超时、受限捕获 stdout/stderr、支持流式输出；
- 返回 exit code/stdout/stderr，不解释工具语义。

### 5.3 `ToolResolver`

从 PATH 与显式覆盖中查找二进制，探测版本，按进程缓存结果，并对缺失/过旧工具
抛出类型化错误。工具 SHA-256 为 opt-in（`GSEEK_TOOL_HASH=1` 或
`ToolResolver(hash_tools=True)`），并持久化到
`GSEEK_CACHE_DIR/tool-hashes.json`（按 path/size/mtime/inode 缓存）。

### 5.4 环境变量

| 变量 | 含义 |
| --- | --- |
| `GSEEK_CACHE_DIR` | 索引缓存根目录 |
| `GSEEK_INDEX_VERIFY` | `1`/`full` 时在 lookup 重哈希缓存索引产物 |
| `GSEEK_MAX_DECOMPRESSED_BYTES` | 覆盖压缩输入解压预算 |
| `GSEEK_TOOL_HASH` | `1`/`full` 时在 manifest/key 记录工具二进制 SHA-256 |
| `GSEEK_<BINARY>` | 显式工具路径，例如 `GSEEK_BLASTN` |
| `GSEEK_*_TIMEOUT` | 支持时的单工具超时覆盖 |
| `LC_ALL` | 工具执行时强制为 `C` |

只会自动记录 allowlist 中的环境变量子集。manifest 的 `params`、
`commands.argv` 与 `stderr_tail` 会原样记录，可能包含敏感值；敏感任务请使用
`record_manifest=False`，或在写入前脱敏。

### 5.5 Workspace

`RunWorkspace` 为每次运行分配临时目录，支持清理，并可通过 `keep_work=True`
保留用于调试。所有输出路径必须位于 workspace 或 index staging 目录内。

## 6. 索引层

### 6.1 策略

`IndexPolicy`：`auto`、`reuse`、`rebuild`、`none`。

- `auto`：复用匹配的缓存条目，或构建一个。
- `reuse`：要求缓存命中。
- `rebuild`：失效并重建。
- `none`：不使用持久索引（适配器支持 subject 模式时）。

### 6.2 内容寻址 key

key 包含适配器名/版本、语义参数、target 内容 SHA-256 与工具版本（启用
`GSEEK_TOOL_HASH` 时还包含工具 SHA-256）。`threads`、`timeout` 等非语义值被
排除。不做 mtime 判断。

### 6.3 缓存布局与 GC

索引按 key 存放在缓存根目录下，带锁文件、staging 目录与原子发布。索引/适配器
目录以 `0700` 创建、索引文件以 `0600` 创建；共享缓存不是安全边界。`index.json`
记录产物大小/SHA-256；lookup 默认校验大小，只有 `GSEEK_INDEX_VERIFY=1`/`full`
（或 `IndexStore(verify_artifacts=True)`）才重哈希。长任务持有会刷新的 in-use
lease；GC/rebuild 会跳过 leased 条目，并在删除前复核目录身份。`IndexStore` 支持
lookup、build、purge 与垃圾回收。`gseek index gc` 默认 dry-run，只有传 `--apply` 才执行。

## 7. 可复现性与 manifest

### 7.1 哈希

- `sha256_file`、`sha256_tree`（确定性 tree hash；拒绝符号链接；有最大条目数限制）
- `canonical_json` / `sha256_json`
- `result_hash` 基于排序后的规范化 records

### 7.2 `recipe_hash`

recipe hash 捕获语义操作：适配器、语义参数、输入、索引 key 与工具版本。在相同
输入/工具的主机之间保持稳定。

### 7.3 Manifest

`gseek.run/1` 记录：

```json
{
  "schema": "gseek.run/1",
  "run_id": "...",
  "created_at": "...",
  "inputs": [],
  "tools": [],
  "index": null,
  "commands": [],
  "params": {},
  "result_hash": "...",
  "environment": {},
  "issues": []
}
```

`write_manifest`/`read_manifest` 负责模型往返；`read_manifest` 默认拒绝大于
64 MiB 的文件。`verify_manifest` 检查记录的文件哈希并重算 `recipe_hash`；
`replay` 重新规划并可比较 `result_hash`；`--check` 在缺少哈希或校验失败时直接
失败。

## 8. I/O 与视图

- `gseek.io`：FASTA/FASTQ 读取、行归一化、`merge_fasta`。
- `gseek.views`：供消费者使用的显式 record 视图。
- 压缩输入默认有 `max(16 MiB, 64 × 磁盘大小)` 的解压预算；
  `open_text(max_chars=...)` 可覆盖。
- 输入路径、序列 ID 与 BWA read group 拒绝控制字符；
  `to_tsv` 转义 tab/换行，避免产生额外列/行。
- 适配器不得在自身 workspace 之外写文件。

## 9. 错误

完整错误表见[错误模型](errors.zh.md)。所有类型化失败都继承 `GseekError`，带有
`code`、`message`、`context`、`hint` 与 `exit_code`。

## 10. CLI

见 [CLI 参考](cli.zh.md)。CLI 是 API 的薄封装；它的 JSON 输出与退出码是自动化
契约的一部分。

## 11. Schema

稳定 schema 字符串：

```text
gseek.alignment/1
gseek.distance/1
gseek.run/1
gseek.index/1
gseek.error/1
gseek.ispcr/1
gseek.primers/1
```

alignment record 示例：

```json
{
  "query_id": "contig1",
  "target_id": "allele_1",
  "query_start": 100,
  "query_end": 580,
  "target_start": 0,
  "target_end": 480,
  "strand": "+",
  "identity": 99.79,
  "aligned_length": 480,
  "target_coverage": 1.0,
  "query_coverage": 1.0,
  "tags": {"identity_method": "blast_pident"}
}
```

Schema 带版本；破坏性变更必须使用新的 schema 字符串。

## 12. 稳定性与限制

- `0.10.8` 是当前版本；生产环境请固定版本。1.0 之前公共 API 仍可能变化。
- 迁移期间可通过 `gseek.compat` 保留 legacy 路径。
- 各工具的后端覆盖不同；见顶部矩阵。
- Manifest replay 要求相同的适配器/工具版本；环境变化可能合理地改变结果，并会
  报告为 replay 不一致。
- 返回[文档首页](index.zh.md)或 [English API reference](https://indexofire.github.io/gseek/api/)。

## 13. 电子 PCR

`gseek.ispcr` 回答比对回答不了的问题：*这对引物是否扩增，产物多大？* 它在进程内
运行——不需要外部工具、不需要索引、不启动子进程——默认使用内置 Rust 扫描器，并保留
纯 Python 回退——因此任何消费者都能把 PCR 确认与比对结果放进同一套结果词汇里。

```python
import gseek

pairs = gseek.read_primers("primers.tsv")            # 或 gseek.primers/1 JSON
result = gseek.ispcr("assembly.fna", pairs, max_mismatches=2)
result.pairs                                          # 阳性引物对名称集合
result.amplicons[0].size                              # 产物长度（bp）
result.to_document()                                  # gseek.ispcr/1
```

```console
$ gseek ispcr -p primers.tsv -q assembly.fna -f tsv
FILE          PAIR    CONTIG  START  END  SIZE  FWD_MM  REV_MM
assembly.fna  HS55_1  ctg3    1250   1583 334   0       0
```

| 概念 | 规则 |
|---|---|
| 扩增判定 | 正向引物匹配某条链、反向引物的反向互补序列匹配同一条链且位于其下游，产物落在该对引物的大小窗口内 |
| 方向 | 两条链都搜索；坐标始终给在正向链、0-based 半开 |
| 错配 | 按引物分别计数；`max_mismatches` 是运行默认值，引物对可覆盖 |
| 插入/缺失 | `max_edits` 开启带间隙的校验（每引物位点的替换+插入+删除总数）；仅在替换扫描无命中时运行，`0`（默认）保持纯替换匹配 |
| 性能 | 默认构建内置 Rust 扫描器（`rust/ispcr`，q-gram 索引 + 带状编辑距离），把逐种子扫描换成每个 contig 一遍：7 对引物 263 → 20 ms（1.7 Mb 基因组）。扩展不可用、引物含 IUPAC 简并碱基或过短、种子预算超出扫描器保证范围，或低复杂度 contig 超过 4096 命中上限时，回退到纯 Python 引擎 |
| IUPAC | 引物中的简并碱基匹配其展开集合；目标序列中的简并碱基计为错配，绝不算匹配 |
| 引物限制 | 引物最长 100 nt，且至少一半为 A/C/G/T；`max_mismatches` 不超过较短引物长度的四分之一（下限 2），`max_edits` 另不超过 5，且不超过可检索的 6 nt 种子数减一（保证预算内总有一个种子完好），既防止不可信引物表触发全基因组 x 引物长度的扫描，也避免带间隙扫描静默漏检 |
| Contig | 一个扩增子只在一个 contig 内——产物不跨 contig |
| 上限 | 种子+校验检索；每个种子最多校验 4096 个命中，低复杂度目标不会拖爆运行时间 |

引物表为 TSV（`name`、`forward`、`reverse`，可选 `min_size`、`max_size`、
`max_mismatches`、`max_edits`）或 `gseek.primers/1` JSON。结果文档为 `gseek.ispcr/1`：每个扩增子
都带产物大小、两个引物位点与各自错配数，无需重跑即可复核；文档同时记录每对引物
生效的 `max_mismatches`/`max_edits`，以及运行级尺寸覆盖
（`min_size_override`/`max_size_override`）；`tool.engine` 记录实际使用的扫描器
（`rust`、`python`，部分引物回退时为 `mixed`）。引物文件以 UTF-8 解码，上限为
16 MiB 和 10,000 对引物。

## 14. 双序列比对

`gseek.pairwise` 是 Edlib 风格的双序列比对器：纯 stdlib 对两条序列做算术（无外部
工具、无索引、无子进程），用 gseek 自己的 `AlignmentRecord` + CIGAR 词汇回答那个
能定论等位基因与引物位点的问题——*这两条序列是否相同，究竟在哪里不同*。

```python
import gseek

gseek.edit_distance("kitten", "sitting")                     # 3
hit = gseek.pairwise_align("ACGTTGCA", contig, mode="infix", max_edits=1)
hit.distance                                                   # 最小编辑距离
hit.alignments[0].target_start, hit.alignments[0].target_end   # 0-based half-open
hit.alignments[0].tags["cigar"]                                # 如 "4=1X3="
hit.alignments[0].query_aligned, hit.alignments[0].target_aligned  # 带空位的序列，"-" 填充

for result in gseek.pairwise_fasta("allele.fa", "contigs.fa", mode="infix", max_edits=2):
    print(result.target_id, result.distance)
```

```console
$ gseek pairwise -q ACGTTGCA -t TTTTACGTTGCAGGGG -m infix
┌───────┬────────┬───────┬─────────┬───────┬─────────┬───────┬───────┬──────────┬───────┐
│ QUERY │ TARGET │ MODE  │ Q_START │ Q_END │ T_START │ T_END │ EDITS │ IDENTITY │ CIGAR │
├───────┼────────┼───────┼─────────┼───────┼─────────┼───────┼───────┼──────────┼───────┤
│ query │ target │ infix │ 1       │ 8     │ 5       │ 12    │ 0     │ 100.00   │ 8=    │
└───────┴────────┴───────┴─────────┴───────┴─────────┴───────┴───────┴──────────┴───────┘
```

| 模式 | 含义 | 报告内容 |
|---|---|---|
| `global` | Needleman-Wunsch，单位代价编辑：两条序列端到端，末端空位计分 | 一条比对；`distance` 为 Levenshtein 距离 |
| `infix` | 半全局（Edlib `SHW`）：query 完整比对，target 中其前后的空位免费——"这段引物或等位基因位于何处" | `max_edits` 内每个不重叠位点（`max_edits` 为 `None` 时只取最佳距离的位点） |
| `local` | Smith-Waterman，`match` / `mismatch` / `gap` 计分（默认 `1` / `-1` / `-2`，线性空位） | 单一最佳得分子串对；`score` 为 SW 得分（无比对时为 `0`） |

| 概念 | 规则 |
|---|---|
| 距离 | Myers 位向量算法（Python 整数作位向量，任意模式长度）；CIGAR 来自回溯 DP——`global` 限制在 `2 × 距离 + 1` 条对角线的带内，`infix` 在每个命中后方 `len(query) + 编辑数` 的窗口上运行 |
| 坐标 | 正向链 0-based half-open；`global` 覆盖两条序列全长，`infix` 始终完整覆盖 query |
| CIGAR | SAM 约定，以 target 为参考：`=` 匹配，`X` 错配，`I` query 多出的碱基，`D` target 多出的碱基 |
| 空位位置 | 重复区内左对齐（首条最优路径优先对角线），与 GA4GH 规范化约定一致 |
| 字母表 | 大写后逐字符比较；不做 IUPAC 展开（`N` 永不匹配）——蛋白序列同样适用 |
| 上限 | `local` 构建完整矩阵，超过 1600 万单元格即拒绝（`--mode local` 的实用上限约为 4 kb × 4 kb）；`infix` 每个 target 最多保留 4096 个候选终点 |
| 性能（纯 Python） | `edit_distance` 10 kb × 10 kb 约 65 ms；`infix` 20 bp 在 1 Mb contig 中约 0.5 s；`global` 5 kb × 5 kb 少量编辑约 55 ms；`local` 2 kb × 2 kb 约 0.6 s。`pairwise_backend()` 当前返回 `python` |

结果文档为 `gseek.pairwise/1`。记录带 `cigar` 与 `edit_distance`（或 `score`）标签、
`identity_method` 为 `pairwise_edit` 或 `pairwise_sw`，以及带空位的 `query_aligned` /
`target_aligned` 字符串，无需重跑即可复核。

## 15. Parity 工具（`gseek.testing`）

消费者（gside/gspec/gmlst）与适配器作者需要确认 gseek 的记录仍然表达消费者旧代码
所表达的含义。`gseek.testing` 把这件事声明化：golden 夹具自带 provenance，消费者公式
是具名库，比较结果报告*哪个字段*漂移了。

```python
import json
from gseek import testing

fields = testing.gside_blast_fields()              # identity=pident，coverage=100*aligned/length
rows = [json.loads(line) for line in testing.read_fixture("tests/parity/golden/diamond_blastp.json")]
testing.compare_records(result.records, rows, fields=fields).assert_ok("diamond vs golden")

# 采集侧：由记录再生成 golden（每条记录一行 JSON）
testing.write_fixture(path, [json.dumps(r) for r in testing.to_golden(result.records, fields=fields)],
                      tool="diamond", version="2.2.9", command="diamond blastp ...")

# shadow 模式：legacy 行 vs gseek 记录，使用同一套库
report = testing.shadow(run_legacy_rows, lambda: gseek.align(...).records, fields=fields)
```

| 概念 | 规则 |
|---|---|
| 夹具 provenance | 首行 `# gseek-fixture: {"tool","version","command"}`；`read_fixture` 只剥离该行，`fixture_provenance` 返回它 |
| 对齐 | 记录与行按 `key_fields`（默认 `query_id`、`target_id`、`query_start`、`target_start`）对齐——记录侧是属性名、行侧是列名，两侧不可能不一致；距离记录用 `("query_id", "reference_id")` |
| 容差 | `FieldSpec.tol` 仅作用于实数；枚举按值比较（`Strand.PLUS` 等于 `"+"`）；其余精确比较 |
| 报告 | `ParityReport.ok`、`.matched`、`.missing`、`.unexpected`、`.diffs`（`FieldDiff` 给出键、字段、期望值、实际值）、`.summary()`、`.assert_ok(msg)` 抛出并点名首个漂移 |
| 仅比较存在的字段 | 行里没有的字段不检查，golden 可以先只有坐标再逐步扩充 |
| 公式库 | `gside_blast_fields`（pident；`100*aligned/length`）、`gside_paf_fields`（`100*nmatch/alen`）、`gspec_blast_fields`、`gspec_paf_fields`（`100*(alen-NM)/alen`）、`gmlst_blast_fields`（`alen/qlen`）、`gmlst_paf_fields`（`100*nmatch/(nmatch+NM)`）、`gmlst_kma_fields`、`gmlst_mummer_fields`——即 dev/compatibility.md §5.1 的公式，按名引用 |
