# -*- coding: utf-8 -*-
"""核心常量定义。"""

# 基团类型
GROUP_TYPES = frozenset({
    "H_donor", "H_acceptor",           # H键
    "aromatic_ring",                    # π 相关
    "charged_positive", "charged_negative",  # 电荷
    "halogen_donor", "halogen_acceptor",  # 卤键
    "metal", "metal_binding", "water", "hydrophobic",  # 其他
})

# 键类型
BOND_TYPES = frozenset({
    "bond",                                     # 未知键级（默认值）
    "single", "double", "triple", "aromatic",  # 化学键
    "constrained", "settle", "virtual",         # 特殊
})

# 原子序数到元素符号的映射（完整周期表）
ATOMIC_NUMBER_TO_ELEMENT = {
    1: "H",    2: "He",   3: "Li",   4: "Be",   5: "B",
    6: "C",    7: "N",    8: "O",    9: "F",    10: "Ne",
    11: "Na",  12: "Mg",  13: "Al",  14: "Si",  15: "P",
    16: "S",   17: "Cl",  18: "Ar",  19: "K",   20: "Ca",
    21: "Sc",  22: "Ti",  23: "V",   24: "Cr",  25: "Mn",
    26: "Fe",  27: "Co",  28: "Ni",  29: "Cu",  30: "Zn",
    31: "Ga",  32: "Ge",  33: "As",  34: "Se",  35: "Br",
    36: "Kr",  37: "Rb",  38: "Sr",  39: "Y",   40: "Zr",
    41: "Nb",  42: "Mo",  43: "Tc",  44: "Ru",  45: "Rh",
    46: "Pd",  47: "Ag",  48: "Cd",  49: "In",  50: "Sn",
    51: "Sb",  52: "Te",  53: "I",   54: "Xe",  55: "Cs",
    56: "Ba",  57: "La",  58: "Ce",  59: "Pr",  60: "Nd",
    61: "Pm",  62: "Sm",  63: "Eu",  64: "Gd",  65: "Tb",
    66: "Dy",  67: "Ho",  68: "Er",  69: "Tm",  70: "Yb",
    71: "Lu",  72: "Hf",  73: "Ta",  74: "W",   75: "Re",
    76: "Os",  77: "Ir",  78: "Pt",  79: "Au",  80: "Hg",
    81: "Tl",  82: "Pb",  83: "Bi",  84: "Po",  85: "At",
    86: "Rn",  87: "Fr",  88: "Ra",  89: "Ac",  90: "Th",
    91: "Pa",  92: "U",   93: "Np",  94: "Pu",  95: "Am",
    96: "Cm",  97: "Bk",  98: "Cf",  99: "Es",  100: "Fm",
    101: "Md", 102: "No", 103: "Lr", 104: "Rf", 105: "Db",
    106: "Sg", 107: "Bh", 108: "Hs", 109: "Mt", 110: "Ds",
    111: "Rg", 112: "Cn", 113: "Nh", 114: "Fl", 115: "Mc",
    116: "Lv", 117: "Ts", 118: "Og",
}


# 运行日志文件名（dii run 的 stdout/stderr tee，以及 web 下载）
RUN_LOG_FILENAME = "dii-run.log"
