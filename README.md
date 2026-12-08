# 储能设备热扩散试验复核

热工试验人员可以离线回放储能设备平面截面在充能、稳态负载和卸载冷却期间的温度分布。每个阶段结束后可查看热点、局部超温和各条热量路径，保存运行断点，也可以用同一份计划继续已完成部分。示例使用合成材料与工况，供台架软件验证。

## 构建与运行

需要 Linux 上的 Clang 14、CMake、Make 和 C++17 标准库。ASan 构建需要 Clang 14 AddressSanitizer 运行库。

```sh
cmake -S . -B build -DCMAKE_CXX_COMPILER=clang++-14 -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
mkdir -p run-output
build/thermal-replay fixtures/rack.plan --output run-output/ramp --stop-after ramp
build/thermal-replay fixtures/rack.plan --output run-output/full --resume run-output/ramp/checkpoint.txt
```

`--stop-after` 接受阶段名，并在该阶段结束后保存结果。恢复时要使用与断点对应的原计划文件。输出目录必须是新目录，父目录必须存在。多个进程写同一目录会争用同一个暂存位置，先持有者负责发布，后到者会报错。进程被强制终止后，若留下同名 `.pending` 目录，确认没有进程再写入后可清理该暂存目录或另选输出位置。同一套二进制、输入和执行环境下，逐阶段恢复与完整运行生成相同的结果。校验和用于发现截断和意外损坏。

## 计划格式

计划为本地纯文本，记录按空白分词，`#` 起为注释。几何声明在第一个阶段之前。名称区分大小写，可用 ASCII 字母、数字、点、下划线与连字符，最多 48 字符。绝对温度用 K。下表中的起止坐标为左闭右开区间，索引从 0 开始。

| 记录 | 字段（按顺序） |
|---|---|
| `thermal-plan` | 版本号 1 |
| `mesh` | x、y 方向单元数，宽、高、厚度（m） |
| `step` | 每个阶段内的步长（整数 ms） |
| `zone` | 名称，x 起止、y 起止，沿材料主轴与垂直主轴的导热率（W/m/K），体积热容（J/m³/K），初始温度及超温阈值（K），可选的主轴旋转角（度） |
| `patch` | 名称，面向 `west`、`east`、`south` 或 `north`，面段起止索引 |
| `phase` | 名称，持续时间（整数 ms） |
| `power` | 分区名，体积发热率（W/m³） |
| `edge` | 面段名，边界类型及参数 |
| `end` | 结束当前阶段 |

矩形材料区必须无重叠地覆盖全网格。边界面段须覆盖四边，东西边按 y 索引，南北边按 x 索引。角单元有两个不同的外露面。每个阶段必须给每个分区和面段各分配一次条件。边界支持 `insulated`、`temperature K`、`flux W/m²` 和 `convection K W/m²/K`，正热流进入试件。阶段结束处可能产生短步，下一阶段从这个时点启用新的输入。计划最多 262,144 个单元、7 天及十亿单元步，分区、面段与阶段各最多 256 个。输入校验或求解失败时命令退出并保留已有输出。

### 各向异性材料主轴

`zone` 记录末尾可带一个可选的旋转角（度），表示材料高导热主轴（第一个导热率方向）相对网格横轴的逆时针夹角，允许范围 ±360°。省略或写成 0 时，材料主轴与网格轴对齐，离散与老计划逐位一致。旋转后导热率按张量

`Kxx = kx·cos²θ + ky·sin²θ, Kyy = kx·sin²θ + ky·cos²θ, Kxy = (kx−ky)·sinθ·cosθ`

变换到网格坐标。交叉扩散项 `Kxy` 用守恒的九点角点模板离散：内部网格角点在四个相邻单元间形成成对的对角耦合，壁面角点则在两个相邻壁面单元间形成切向耦合，所有耦合都成对反号，因此全域与每个分区的能量库存严格闭合。定温或对流面段才会激活壁面切向耦合；当定温（或对流）面段与绝热面段在角部交会时，该角点的切向耦合在两侧一并关闭，矩阵保持对称，且绝热面段的累计净法向热恒为零，不会因为斜向导热出现额外流入。分区之间沿内部角点与壁面切向的交换计入 `exchange`，面段汇总只含真正穿过试件外表面的法向能量，两者可由同一次运行相互核对。

## 结果解释

- `summary.csv` 记录每阶段每材料区的相对 273.15 K 热库存、发热量、边界净入热、来自相邻区的净入热及平衡残差。全域统计时，分区交换项应相消。热点包含起始和每步步末样本，同温时取最早时点及行优先排列的第一个单元。
- `first_over_ms` 是阶段内温度严格高于阈值的首个样本时刻，空值表示没有超温样本。`cell_s_over` 把每步步末超温单元数乘以该步时长后求和。
- `patches.csv` 按阶段和物理面段拆解热流。材料区净边界热等于所属外露面上的累计能量，总边界热与面段汇总一致。
- `field.csv` 包含末时刻的单元中心位置和温度。`checkpoint.txt` 同时保存末场和已完成阶段的台账。

求解器采用守恒的面通量、相邻半单元串联热阻，以及后向欧拉推进。在同一个离散时步上核对计算出的库存增量与发热、散热和区域交换。粒度应由空间和时间收敛试验确定，避免用粗步长解读短热脉冲。

## 参考解与内存验收

CTest 包含解析衰减、稳态制造解、混合边界、非均匀界面、中断恢复，以及一组各向异性专项测试：旋转张量的相似不变量、零角逐位退化、90° 主轴互换、旋转制造解的二阶空间加密、纯交叉扩散壁面通量、定温/绝热角部交会、旋转材料界面的等量反向交换和可选角度的计划解析。用 ASan 单独编译并运行同一套测试，然后在最大支持网格分别回放普通构建和 ASan 构建。普通构建通过进程的 Linux `VmHWM` 读取峰值常驻内存，上限定为这个夹具下的 96 MiB；`fixtures/memory_rotated.plan` 在同一 262,144 单元网格上铺满旋转材料，使角点交叉耦合数量达到最大，用于核对旋转路径的内存预算。

```sh
cmake -S . -B build-asan -DCMAKE_CXX_COMPILER=clang++-14 -DCMAKE_BUILD_TYPE=Debug -DTHERMAL_ASAN=ON
cmake --build build-asan --parallel 4
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 ctest --test-dir build-asan --output-on-failure -V
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 cmake \
  -DRELEASE="$PWD/build/thermal-replay" -DSANITIZED="$PWD/build-asan/thermal-replay" \
  -DCASE="$PWD/fixtures/memory.plan" -DOUTPUT_ROOT="$PWD/run-output/memory" \
  -P tools/acceptance.cmake
```
