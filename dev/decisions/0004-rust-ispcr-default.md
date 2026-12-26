# ADR 0004: ispcr 默认使用 Rust 加速器，Python 作为回退

日期：2026-12-26
状态：Accepted

## 背景

`gseek.ispcr` 的纯 Python 实现是逐引物种子的 `bytes.find` 扫描：7 对引物约
263 ms/基因组，30 对约 1130 ms/基因组，且受 GIL 限制，线程无法加速。`rust/ispcr`
的 q-gram 索引实现把同一任务降到约 20 ms/基因组（7 对约 13×，30 对约 51×）。
此前 Rust 扩展是独立可选 wheel，默认 `pip install gseek` 仍然走 Python。

## 决策

1. 主 `gseek` 包默认构建并分发 Rust 扩展 `gseek._ispcr_fast`；根
   `pyproject.toml` 使用 maturin 混合项目构建（`manifest-path` 指向
   `rust/ispcr/Cargo.toml`）。
2. 运行时仍优先使用 Rust：`import gseek._ispcr_fast` 成功则走 Rust 扫描器。
3. Python 引擎保留为回退：扩展不可用、短引物或 `max_mismatches` /
   `max_edits` 使 8 nt 种子覆盖保证不成立时，使用 Python 实现；两条路径结果必须
   一致，由 `tests/test_ispcr.py` 做 parity 校验。
4. `rust/ispcr/Cargo.lock` 纳入版本控制，CI 覆盖 Rust 单元测试和打包 wheel 中
   `ispcr_backend() == "rust"` 的断言。

## 后果

- 默认 wheel 变为平台/Python 特定标签（不再是 `py3-none-any`）；源码构建需要
  Rust 工具链（`cargo`）。
- 核心仍然零第三方 Python 运行时依赖；Rust 扩展随包内置。
- 独立 `gseek-ispcr-fast` wheel 不再是默认安装路径；旧的处理独立 wheel 的
  构建配置移除。

## Alternatives

- 继续把 Rust 作为可选 extra：保留小体积纯 Python wheel，但默认用户拿不到
  10–50× 的性能收益，与本决策目标不符。
- 删除 Python 引擎只依赖 Rust：会失去源码无构建运行能力和短引物覆盖保障，
  且与“Python 作为底线回退”的要求不符。
