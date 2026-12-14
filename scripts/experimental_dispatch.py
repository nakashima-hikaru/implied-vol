"""Exact inverse of Experimental's runtime-FMA wiring, not a numerical proof.

Keep the existing source certificates authoritative: restore only the named
inline annotations, wrappers, arguments and calls. In particular never skip
over a function body, replace a floating-point expression, or repin an old
certificate. Hardware and baseline must both implement fused mul_add.
"""
from hashlib import sha256

INLINE = '''#[cfg_attr(
    all(target_arch = "x86_64", not(target_feature = "fma")),
    inline(always)
)]
'''
DEFAULT = '#[cfg_attr(not(all(target_arch = "x86_64", not(target_feature = "fma"))), inline)]\n'


def once(source, old, new):
    if source.count(old) != 1:
        raise ValueError(f"unexpected FMA dispatch pattern: {old!r}")
    return source.replace(old, new, 1)


def binding_bytes(path):
    # In the pinned fearless_simd, SimdFloat::mul_add_precise dispatches to
    # self.simd.mul_add_precise_f64x2 after two SimdInto<Self, S> calls.
    # Their SimdFrom<T, S> for T implementation returns the input unchanged.
    # Restore only that precise spelling, never an unfused operation.
    source = path.read_bytes()
    if path.name != 'lanes.rs':
        return source
    return once(source, b'''        // Call the same precise backend operation directly. In fearless_simd
        // 1.0 both operands are already f64x2; the two identity SimdInto
        // conversions can otherwise stay out of line without LTO.
        Self(self.0.simd.mul_add_precise_f64x2(self.0, b.0, c.0))''',
                b'        Self(self.0.mul_add_precise(b.0, c.0))')


def restore_inline(source, inline, plain=()):
    for name in inline:
        prefix = 'fn ' + name
        source = once(source, INLINE + DEFAULT + prefix, '#[inline]\n' + prefix)
    for name in plain:
        prefix = 'pub(super) fn ' + name + '('
        source = once(source, INLINE + prefix, prefix)
    return source


def unwrap(source, name, params, args, visibility=''):
    # Only the signature and dispatch line; the implementation remains intact.
    kernel = name + '_kernel'
    old = (f'    fma_kernel!({kernel}({args}))\n}}\n\n{INLINE}'
           f'{visibility}fn {kernel}({params}) -> f64 {{\n')
    return once(source, old, '')


def restore_small(source):
    source = restore_inline(source, ('dual_mills', 'forward_D', 'tensor_seed',
                                     'rank_seed<', 'rank_seed_shape'))
    source = once(source, '''// One shared finish for the finite, small-rank and wing seeds. Keeping
// this dispatch boundary separate avoids cloning the entire direct-D
// recurrence into each seed branch of the generic x86-64 binary.
''', '')
    source = unwrap(source, 'finish', 'a: f64, b: f64, s: f64', 'a, b, s')
    source = unwrap(source, 'adaptive_rank_seed',
                    't: (&[f64], usize), degrees: [u8; 2], x: f64, y: f64',
                    't, degrees, x, y')
    for call in ('tensor_seed::<7, 9>(&WING_PACKED[k], x, y)', 'central::atm(b)',
                 'central::balanced(a, b)', 'central::deferred(a, b)',
                 'upper::small_upper(a, b)', 'upper::wide_upper(a, b, cap)'):
        source = once(source, f'fma_kernel!({call})', call)
    return source


def verify_runtime_fma(root):
    """Also cover the macro definition and the two files outside small.rs."""
    module = root.with_suffix('.rs').read_text()
    start = module.index('#[cfg(all(target_arch = "x86_64"')
    macros = module[start:module.index('mod lanes;')]
    if (module.count('macro_rules! fma_kernel') != 2 or
            sha256(macros.encode()).hexdigest() !=
            '1ae02efc73f8c11a857aee1c39cc3c22a0265c763f6f291f24f21614d033a3a2'):
        raise ValueError("review the CPU gate and both kernel expansions")

    if sha256(binding_bytes(root/'lanes.rs')).hexdigest() != (
            '40502418e5f024c8a4a522b52e1a9b226e126906bf9aca14496fd56c336d6f32'):
        raise ValueError("unreviewed changes in the paired backend")

    direct = restore_inline((root/'small/direct_d.rs').read_text(), ('base', 'odd_series'))
    upper = restore_inline((root/'small/upper.rs').read_text(),
                           ('gap_fast', 'from_probability', 'from_delta', 'mills_sum_fast',
                            'compact_mills_sum', 'finish_upper'), ('small_upper', 'wide_upper'))
    upper = unwrap(upper, 'market_upper', 'a: f64, gap: f64, cap: f64', 'a, gap, cap', 'pub(super) ')
    # Whole files immediately before dispatch, including all selection guards.
    for source, expected in [
        (direct, '5c6ed74a6f1b619506f46299fbf0c100057a8988cd7c4effc23c485ebd65a712'),
        (upper, '66d74c4454da378eb4d7bb588d80576ce99dcc0ff61f9ea19da21b3fb62f02c6'),
    ]:
        if sha256(source.encode()).hexdigest() != expected:
            raise ValueError("non-dispatch change in direct-D or upper kernel")
