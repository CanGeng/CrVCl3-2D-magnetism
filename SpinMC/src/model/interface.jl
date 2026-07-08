#=
Model 接口层。

约定：一个 `AbstractModel` 描述体系的**不可变物理定义**（邻居表、耦合、外场、
各向异性等），不持有自旋构型（state）。state 由调用方独立持有，从而可以让同一个
Model 被多个温度点 / 多个线程共享只读。

Sampler 通过下列接口方法驱动任意 Model。所有热点方法应对具体 Model 类型内联、
静态派发，保证内层循环零动态派发、零分配。

必须实现的方法：
  nsites(model)                         -> Int             站点总数
  spintype(model)                       -> Type            单个自旋的类型 (Int8 / SVector)
  init_state(model, rng)                -> state           生成一个初始构型
  getspin(state, i)                     -> spin            取第 i 个自旋 (线性索引)
  setspin!(state, i, spin)              -> spin            置第 i 个自旋
  total_energy(model, state)            -> Float64         全局能量 (校验/初始化用)
  delta_energy(model, state, i, newspin)-> Float64         把站点 i 改成 newspin 的 ΔE
  propose(model, rng, state, i, width)  -> newspin         生成候选自旋 (Metropolis 用)

可选（团簇算法用，仅部分模型实现）：
  supports_cluster(model)               -> Bool            默认 false
  neighbors(model, i)                   -> 可迭代 (j, Jij)  站点 i 的邻居及耦合

可选（自适应步长；连续自旋模型实现）：
  has_tunable_proposal(model)           -> Bool            默认 false
=#

abstract type AbstractModel end

# ---- 必须实现（无默认，缺失时给出清晰报错）----
nsites(m::AbstractModel)         = error("nsites not implemented for $(typeof(m))")
spintype(m::AbstractModel)       = error("spintype not implemented for $(typeof(m))")
init_state(m::AbstractModel, rng) = error("init_state not implemented for $(typeof(m))")
total_energy(m::AbstractModel, state) = error("total_energy not implemented for $(typeof(m))")
delta_energy(m::AbstractModel, state, i, newspin) = error("delta_energy not implemented for $(typeof(m))")
# propose 带 width：离散模型忽略 width；连续模型用作锥角步长
propose(m::AbstractModel, rng, state, i, width) = error("propose not implemented for $(typeof(m))")

# ---- 可选：团簇能力 ----
supports_cluster(::AbstractModel) = false

# ---- 可选：自适应步长 ----
has_tunable_proposal(::AbstractModel) = false

# ---- 可选：over-relaxation 反射移动的 ΔE ----
# 绕局域场反射精确保持交换+塞曼（双线性+线性）能量，故其 ΔE 仅来自各向异性等
# 非双线性项。模型可特化此方法，跳过在通用 delta_energy 里重复的邻居求和。
# 默认安全回退到通用 delta_energy（结果与旧行为一致）。
@inline reflection_delta_energy(m::AbstractModel, state, i, newspin, oldspin) =
    delta_energy(m, state, i, newspin)
