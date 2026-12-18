"""The accurate Python model of tara: one module per Rust module, transcribed from its text before the Cyrius twin (D3).

Every function keeps its Rust name, operation order and literals, so scripts/oracle/model_check.py can hold the two
readings together function by function. Arithmetic is Python's binary64; every transcendental goes through `num`.
"""
