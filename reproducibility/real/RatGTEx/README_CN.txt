RatGTEx Liver Kinship LMM: 服务器下载与正式运行
================================================

一、这是什么
本包只包含代码，不包含 RatGTEx 的真实基因型、表达矩阵或 FASTQ。
本地没有下载真实研究数据文件；下载在你登录服务器后执行。
数据固定为 RatGTEx v4、GRCr8/rn8、Liver，预期 411 只大鼠。
不是小鼠，也不是 AIL_HIP。表达为官方已经标准化的个体级表达矩阵。
不需要重新比对 RNA-seq，也不把官方 eQTL 结果当成自己的计算结果。

二、上传后运行
把 RatGTEx-Liver-LMM-server.zip 上传到服务器的 $HOME。
请在 bash 中执行以下命令，不能直接把一个目录路径当作命令运行：

set -euo pipefail
CODE_DIR="$HOME/RatGTEx-Liver-code-$(date +%Y%m%d_%H%M%S)"
unzip "$HOME/RatGTEx-Liver-LMM-server.zip" -d "$CODE_DIR"
cd "$CODE_DIR/RatGTEx-Liver-LMM-server"
module load R/4.5.2
module load slurm/24.11.1
read -r -p "输入服务器项目盘或 scratch 的新结果目录绝对路径: " RUN_ROOT
export RUN_ROOT
export R_MODULE=R/4.5.2
export B_PERM=20
export MAX_PARALLEL=4
bash setup_server.sh
bash download_server.sh
bash submit_all.sh

如果服务器 Python 小于 3.10，需要先加载本集群可用的 Python >=3.10 模块。
不要照抄不存在的 Python 模块版本；module avail python 可查看可用版本。
某些分区需要账户、分区、QOS；按本集群要求给 sbatch 增加参数。
这些集群限制不能在本机验证。本包没有代你登录或提交服务器任务。
正式脚本不提交小测试。setup 只安装依赖，不运行模拟或扫描。
下载和依赖安装需要服务器联网；默认在登录/传输节点完成。
下载可能较久，建议在 tmux/screen 会话执行；中断后重新运行下载脚本可续传。
不要把大量数据放入容量紧张的家目录。下载器显示可用空间，但不保证配额足够。
全队列 VCF 可能很大，预处理另生成剂量矩阵、逐基因检查点和关联结果。
请先确认项目盘配额；本包不假定文件大小，也不会删除输入或结果来腾空间。

三、任务链
1. submit_prepare.sbatch: 1 CPU / 32 GB / 最长 48 小时，生成全部准备输入。
2. submit_scan.sbatch: 20 个数组任务，对应大鼠常染色体 1--20；默认最多同时 4 个。
   每个任务 1 CPU / 16 GB / 最长 120 小时。这是资源上限，不是预计耗时。
3. submit_finalize.sbatch: 全部数组任务成功后，统一合并所有基因计算原有 FDR。
   1 CPU / 16 GB / 最长 12 小时。
使用 afterok 依赖，前一步失败时后一步不会继续，不能把缺少的染色体当成完整结果。
下载完成后才提交任务，因此计算节点不需要联网下载。
BLAS/OpenMP 每任务限制为单线程，防止多个任务相互抢占线程。
默认 ALPHA=0.05、B_PERM=20、SEED=20261115。不限制基因数或每基因 SNP 数。
若要改变 B，请在提交前设置，且使用新的结果路径，不能混合已有检查点。

四、预处理细节
读取官方 Liver 411 个样本 ID，表达、基因型和协变量按完全相同的 ID 顺序对齐。
缺失样本或重复 ID 会报错；不会擅自截断、改写 ID 或删除样本。
表达 BED 前 4 列是坐标和 phenotype_id，其余为样本。
BED start 是 0-based，TSS 取 end=start+1，cis 窗口是 TSS +/-1,000,000 bp，含边界。
使用官方标准化表达，不再重复 log/分位数/逆正态转换。
只保留常染色体、有限且有变异的表达基因；没有可用 cis SNP 的基因单独记录。
固定效应包含截距和官方 expression covariates 文件中的全部可用数值变量。
协变量居中标准化；删除与截距重复的常量及线性相关列，保存删除清单。
不根据关联显著性、p 值或 eGene 数调整协变量。

基因型流式读取全队列 VCF，但只对 Liver 411 个样本计算质量控制及剂量。
限定 PASS 或未设置 FILTER 的双等位 A/C/G/T SNP；不把 indel 当成 SNP。
优先读取 FORMAT/DS；该记录没有 DS 时读取二倍体 FORMAT/GT。
有 DS 但某个样本 DS 缺失时，不私自用该样本 GT 替换。
在 Liver 子集内计算 MAF >=0.05、缺失比例 <=0.05；通过后按 2*AF 均值填补缺失。
过滤单态 SNP。扫描矩阵仅保存所有 cis 窗口并集内的质控 SNP，降低存储。
不对扫描用 SNP 做 LD 删减，不根据 SNP 的 p 值筛选输入。

亲缘矩阵使用全部常染色体通过质控的 SNP，另行选择 GRM 标记：
按坐标顺序贪心选择；标记间隔至少 50 kb；与 500 kb 内已经保留标记的 r^2 <=0.2。
这是本包明确实现的贪心 LD 稀疏化，不声称与 PLINK indep-pairwise 完全相同。
每个标记按 (ALT dosage-2*AF)/sqrt(2*AF*(1-AF)) 标准化。
K 为标准化标记外积的均值；每条待检验染色体使用排除该染色体标记的 LOCO K。
各 LOCO K 的平均对角线归一化为 1；至少需要 1,000 个染色体外 GRM 标记。
不对 K 或表达人为加入信号，不保证一定产生显著基因。

五、你的原始算法
lmm_egene_subject_ri_rcpp.R 是原文件的逐字节副本。
MD5: 232a369f23dc5e1af0d0cd500ef8e3d2
原始文件没有修改，也没有用其他软件替换统计计算。
scan_one_gene_lmm_kinship: 原有 HE 方差估计及截断、特征分解、批量调整相关扫描。
permutation_T_for_many_genes_kinship: 原有基因型行置换，固定观测 lambda 和 X/K。
contrastive_fdr: 对全部准备好的常染色体基因共同计算原有保守 +1 版本 FDR/q 值。
不是每条染色体各自做 FDR，不是改成 BH 或 Storey qvalue，也不是只分析已知 eGenes。
LOCO 是本数据的 K 构建选择，没有修改你的核心统计函数。

重要限制：在亲缘数据中固定 X/K 后任意置换基因型行，不自动具备零假设交换性。
本包保留原实现用于复现，不声称因此严格保证有限样本 FDR。
函数名中的 REHE 不等于有约束估计：原实现是无约束 HE 求解后截断负方差分量。
当原估计器产生极大 lambda 或无效 SNP 统计量时，任务报错并记录，不悄悄删除 SNP、
截断 lambda、更换估计器或降低显著性阈值。需查看日志后另行讨论数值问题。
缺少真实输入格式端到端验证，因为你要求真实数据只在服务器下载。

六、结果在哪里
$RUN_ROOT/raw/                   服务器下载的个体级输入及 SHA256 清单
$RUN_ROOT/prepared/              二进制矩阵、LOCO K、cis 索引、样本及协变量清单
$RUN_ROOT/prepared/preparation_summary.csv
$RUN_ROOT/prepared/preparation_config.json
$RUN_ROOT/results/kinship/chr01/ ... chr20/
  geneXXXXX.rds                 每基因原始扫描、背景及完成状态，可断点复用
  associations_original.tsv.gz  本染色体全部检验的 SNP-gene 关联
  gene_results_no_fdr.csv        未全局校正的逐基因汇总
  gene_background_original.rds  该染色体每基因 B 次背景最大值
  progress.txt / SUCCESS
$RUN_ROOT/results/kinship/global_results/
  gene_results_original.csv     全部测试基因、lead SNP/p、T_gene、lambda、原有 q 值
  significant_eGenes_original.csv
  FDR_thresholds_original.csv
  gene_background_original.rds
  association_files.csv / analysis_scope.csv / run_summary.json / configurations.rds
  sessionInfo.txt / SUCCESS
代码目录/logs/                  Slurm 日志
不会计算真实数据的 Power/FDP；没有已知真假标签就不能直接得到这些指标。

七、看进度
回到解压后的代码目录，设置同一个 RUN_ROOT，然后执行：
bash check_progress.sh
squeue -u "$USER"
任务号保存在 $RUN_ROOT/submission.env；Slurm 实际退出状态可用 sacct 查看。

八、失败和续跑
重复 submit_all.sh 会拒绝重复提交，防止两个任务同时写同一检查点。
下载中断：重新执行 bash download_server.sh。
预处理失败：先看 rat_liver_prep 的日志。其输入/输出不自动删除或覆盖；
未完成的 prepared 目录应保留排查，修正后使用新的准备/运行目录。
扫描失败：排查具体 chr 日志后，使用原 submission.env 恢复环境，单独 sbatch
对应的 --array=染色体号 submit_scan.sbatch。成功的基因会从检查点复用。
不要在其他任务还活跃时重跑同一染色体。
若任务被强制杀死而残留 .RUNNING.lock，先确认没有活跃写入者，再由你决定清理锁。
旧 final 任务若依赖失败，需要在所有扫描成功后重新提交 submit_finalize.sbatch。
R 与 Rcpp 版本、核心代码、B、样本输入变化时，不能混用旧检查点。

九、离线验证
本机验证只使用合成数据。正式运行不自动运行这些测试。
Python: test_prepare.py 覆盖 DS/GT、缺失、样本重排、cis 边界、协变量方向/冗余、
20 条染色体转换、LOCO 矩阵、禁止混用目录及缺失样本报错。
R: test_original_core.R 检查二进制互操作、稠密 GLS 参考计算、20 条染色体完整扫描、
全局 FDR/q 值与原函数一致，以及检查点续跑。原始核心 MD5 前后保持不变。
集群上的 R/Slurm 模块、队列和真实全量下载/运行尚未执行，不能说已验证正式结果。

十、数据来源及引用
https://ratgtex.org/
https://ratgtex.org/download/
https://ratgtex.org/about/
https://github.com/daniel-munro/ratgtex-server-data
官方 Liver 来源研究：Genetic mapping of multiple traits identifies novel genes for
adiposity, lipids, and insulin secretory capacity in outbred rats。
发表时引用来源研究与 RatGTEx，遵守门户数据使用说明。
下载 URL 固定为 v4/rn8，不会自动改用未来版本或混用 rn6/rn7 坐标。
下载后的 SHA256 用于本次运行溯源，不是假称发布方提供的校验和。
