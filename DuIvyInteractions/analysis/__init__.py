# -*- coding: utf-8 -*-
"""MD 分析纯函数层。"""

from .water_chain import (
    ALGORITHM_VERSION, CONTACT_DISTANCE, DEFAULT_HBOND_ANGLE,
    DEFAULT_HBOND_DISTANCE, DEFAULT_MAX_WATERS, MAX_WATERS_ALLOWED,
    TIE_BREAK, WaterChainError,
    WaterChainFrame, WaterChainQuery, WaterChainResult, WaterChainSummary,
    analyze_water_chain)

__all__ = [
    "ALGORITHM_VERSION", "CONTACT_DISTANCE", "DEFAULT_HBOND_ANGLE",
    "DEFAULT_HBOND_DISTANCE", "DEFAULT_MAX_WATERS", "MAX_WATERS_ALLOWED",
    "TIE_BREAK",
    "WaterChainError", "WaterChainFrame", "WaterChainQuery",
    "WaterChainResult", "WaterChainSummary", "analyze_water_chain",
]
