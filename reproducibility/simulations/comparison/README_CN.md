# LMM-eGene 与 FastQTL：18 个正式规模，Kinship 修复版 v3.1

请用新目录提交，勿混用旧版分块。worker.R 调用 lmm_egene_cached_kinfix.R。原始 user_original_core.R 和 lmm_egene_cached_v3.R 均未改动。模拟设计、随机种子、原方差比估计、每基因置换和全局多重检验规则保持不变。

Kinship 中偶尔出现残差方差估计非正、方差比极大的边界情况。对 lambda >= 1e6 的基因，以 B 表示 X 的正交补基，C = B'KB + I/lambda，R'R = C，采用 W = R^(-T)B'，因此 W'W = lambda P。该比例在相关系数中抵消。观测和所有置换共享同一分解；并列最大值在白化坐标内复核。不放宽误差容限，不替换随机种子、不排除基因。此数值修复不保证边界方差估计的统计校准。paired_genes.csv 新增 lmm_lambda 和 kinship_boundary 两列供追溯。

安装时自动运行 verify_kinship.R，独立用带约束的 GLS 方程组验证常规和极端方差比、并列 SNP 及 20 次置换；未通过不提交。手动复查可在安装后的代码目录设置 OUTDIR 并 source server_environment.sh，再运行 Rscript --vanilla verify_kinship.R。

Linux x86_64 + Slurm。服务器和本地使用相同的 18 个正式设置和种子。每个设置只跑一次，不能将同一配置在两台机器上的执行算作独立重复。默认开启 INCLUDE_RAW=1 额外运行未汇总的细胞级 FastQTL，细胞并非独立样本，此项作为敏感性对照。

## 参数与方法
- 每个正式规模一个独立混合信号数据集，6000 个基因、5400 个无效基因，弱/中/强各 200 个真基因，一基因一个加性因果 SNP，随机正负方向。固定种子详见 simulation_grid.csv。未生成单独全零数据，不筛选或重新抽取结果。每点只有一次，因此 FDP 是一次实验的实现值，不能当作重复模拟的经验 FDR。
- 22 个模拟染色体区段。msprime 模拟重组、突变和 LD，MAF >= 0.05、MAC >= 10，质控后按目标密度随机稀疏化，再按 TSS 上下游各 1 Mb 取实际位点。不同基因可共享变异。为满足 Kinship 密度，创始群体有效规模设为 18000，其余 10000；不是受检样本数。固定协变量为截距、年龄、性别、批次和 5 个背景基因型 PC；单细胞额外加入 4 个细胞技术协变量。cis 效应按校正固定协变量后方差标定。
- Subject RI：500 名供体，1 至 6 万细胞、间隔 1 万。200/200/100 名供体贡献 2%/28%/70% 的细胞；供体随机截距方差 8%，cis 目标方差 0.3%/0.8%/2.5%。FastQTL 按供体计算表达及协变量均值，LMM-eGene 使用细胞。每基因约 1000 SNP。
- Kinship：400 至 900 人、间隔 100。与小模拟占比对齐，取最接近总人数三分之一的整组十人三代家系，其他为单例。50000 个独立于测试区段的背景标记用于估计 K，平均对角为 1。随机效应协方差 0.45 K，cis 目标方差 1.8%/4%/7.5%。每基因约 3500 SNP。原始行置换在亲缘结构下不自动保证可交换。
- Low rank：1000 至 6000 人，间隔 1000，50 个已知高斯因子。随机效应协方差 0.60 UU'，UU' 平均对角为 1，cis 目标方差 0.08%/0.25%/1%。每基因约 1000 SNP。
- LMM-eGene V3 原始汇总置换背景，20 次置换，跨 6000 个基因统一估计 q；FastQTL 原生程序 --permute 1000，以 Beta 近似基因 P 值调用 Storey qvalue。两者均按 gene q <= 0.05 选择。Power = TP/600，FDP = FP/max(1,TP+FP)。时间为方法准备、批次处理和校正的实际耗时，排除数据模拟、共享预载、编译和报表。sum_batch_sec 是批次累计，不能当实际耗时。各方法交替先后顺序，相同工作进程数，各进程单 BLAS 线程。置换次数不同，测量的是流程而非相同统计检验或单独内核。

## 结果索引
- metrics.csv：两方法每个配置一行，含发现数、TP、FP、Power、FDP、分层 Power、各段时间、AUC、5 个误报预算下的 Power。paired_comparison.csv 中差值为 LMM-eGene 减对照，speedup 为对照 wall_sec 除以 LMM-eGene wall_sec。
- paired_genes.csv：用 setting + gene_id 唯一标识每条记录。每个配置 6000 行，总计 108000 行。记录模拟真值、组别、坐标、因果 SNP、两方法各自 lead SNP、名义 SNP P、gene q 和入选标记。lead SNP 不一定是同一位点。fastqtl_gene_perm_p、fastqtl_gene_beta_p 分别是 FastQTL 的经验及 Beta 拟合基因 P。lmm_gene_perm_p_diagnostic 是补算的 (1+置换最大值大于等于观测最大值的次数)/21，最小值 1/21，未用于原始 LMM-eGene 筛选，不能直接与 Beta P 等同。
- matched_FP.csv：0、1、5、10、20、50、54、100 的 FP 上限。使用模拟真值，按 LMM 观测最大绝对调整相关 T_obs 降序和 FastQTL beta_p 升序分别扫描，取不超过上限的最大集合。并列成组处理、不拆开；核查 actual_FP 是否相同。固定误报比较不替代主分析。54 个误报对应 1% FPR。
- ROC_all.pdf：每个配置一页完整 ROC 和 FPR <= 2% 放大图。分组目录另有 ROC.png、ROC.pdf、ROC_points.csv、truth.tsv 和全局 FDR 原始背景。FPR = FP/5400，TPR = Power。AUC 以梯形积分计算并与秩和公式交叉验证。
- 同时保留三种结构全部结果，不因某项指标未改善而换种子。真实计算耗时以实际完成为准。

## 在另一台 Linux 服务器独立复现
安装需要 R、gcc/g++、make、curl、tar、bzip2、sha256sum 和可用的 Slurm。内置 FastQTL、Rmath 和 qvalue 源码，安装阶段仍需网络访问 CRAN、micromamba、conda-forge 和 PyPI。选所有计算节点可访问且可执行文件的共享项目盘或 scratch，路径不要含空格。建议预留至少 300 GB，并核对配额、分区和时限。上传压缩包到 $HOME。
```bash
(
set -e
module load R/4.5.2
module load slurm/24.11.1
read -r -p "共享项目盘或 scratch 的绝对路径: " BASE
[[ "$BASE" = /* && -d "$BASE" && -w "$BASE" ]] || exit 1
RUN=$(mktemp -d "${BASE%/}/egene18.XXXXXXXX")
echo "Run: $RUN"
unzip -q "$HOME/egene_full18_cpu.zip" -d "$RUN"
cd "$RUN/egene_full18_cpu"
export OUTDIR="$RUN/results" MAX_PARALLEL=1 INCLUDE_RAW=1
unset R_MODULE
bash launch.sh
)
```
直接继承已加载的 R 环境。每个任务申请 4 核、96 GB、120 小时，同时只运行一个配置。原始细胞版明显增加耗时，可能超过单任务时限；如只复测原图两种方法，可在首次提交前改 INCLUDE_RAW=0。主结果为 results/summary（18 个配置），原始细胞版另存 results/summary_cell（6 个配置），每个目录的 completion.csv 中 complete 必须全部为 TRUE。summary/audit.csv 包括所有已完成的方法。三种方法的 wall_sec 不要与 sum_batch_sec 或 Slurm 的 Elapsed 混算。

查看任务：squeue -u "$USER"。日志在代码目录 logs/，安装日志为 setup.log，提交信息为 submission.log。安装失败时先查依赖、网络和 tools/Rmath_configure.log，在原代码目录重新导出相同 OUTDIR、MAX_PARALLEL 和 INCLUDE_RAW 后再运行 bash launch.sh。若已有数组作业号，不要重复提交。

任务中断后，先通过 sacct 确认原作业已结束。检查失败任务目录中的 .running 锁，只有确定无任务使用时才可用 rmdir 移除该空目录。保持原代码、工作路径、依赖和参数不变，在代码目录导出相同 OUTDIR 和 INCLUDE_RAW，清除旧环境的 PYTHON_BIN、FASTQTL_BIN_DIR、KIN_BLAS、CPP_CACHE；通过 sbatch --export=ALL --array=失败编号 mixed.sbatch 仅恢复失败配置；待全部结束后用 sbatch --export=ALL summary.sbatch 重建汇总。恢复过的未完成方法 wall_sec 和 CPU 时间均记为 NA，以免把剩余时间当作全程时间。

## CPU 计时版
每个配置只生成一次数据，每种方法各运行一次。主进程和 4 个 PSOCK worker 在方法准备前与校正完成后分别读取 Linux proc.time()，统计自身及已等待结束的子进程，覆盖 FastQTL、Python 和压缩等外部进程。user_cpu_sec 和 sys_cpu_sec 均已含子进程，二者之和为 cpu_sec；child_cpu_sec 是其中一部分，不要再加。各方法目录 process_cpu.csv 为逐进程记录。wall_sec 仍是原方法的实际经过时间。两者不含模拟数据生成、集群启动、编译及最终报告。不要将 CPU 时间除以 4 当成实际耗时。
汇总成功后取 results/timing_results.tar.gz。all_times.csv 含 42 条记录（不跑原始细胞则为 36 条），adjacent_changes.csv 按方法与结构检查是否逐点增加。panel_b_wall_sec 和 panel_b_cpu_sec 分别为墙钟和 CPU 时间图，cell_only 为单独的原始细胞对照；默认 PDF，R 支持 cairo 和 TIFF 时同步生成 1000 dpi TIFF。保留真实波动，不做强制单调拟合。不同节点仍可能有负载差异。
