#!/usr/bin/env python3
"""Exact rational certificate for AS1's rounded degree-five atan polynomial.

Only the standard library is required. Numerical Remez fitting is optional and
is not used as proof. This checker proves approximation of atan(sqrt(q))/sqrt(q)
with an alternating integral series and Bernstein hulls of an exact polynomial.
It separately bounds the four tail FMA roundings under RN-even/gradual
underflow; the full AS1 correction remains a separate conditional certificate.
"""
import argparse, hashlib, json, math, re, struct
from fractions import Fraction as F
from pathlib import Path

if not __debug__:
    raise RuntimeError('Verification requires Python assertions enabled; do not use -O')

U = F(1, 2**53)
FIT_MAX = F(1, 120) * (1 + 16*U)
PROOF_MAX = F(1, 50)
BITS = (0x3ff0000000000000, 0xbfd5555555554dde, 0x3fc999999947d463,
        0xbfc24923ee7916eb, 0x3fbc709e301f27e7, 0xbfb6c9831b2f66d6)
COEFFICIENTS = tuple(F.from_float(struct.unpack('>d',struct.pack('>Q',x))[0]) for x in BITS)
SERIES_DEGREE = 20
ARITHMETIC_HASHES = {
    'atan_tail': '4af73c415f6c27119142eed897e6effc97c13fec032e80786619ed5d26e0e07a',
    'slope': '8086d6cc752e213acb7c7630f1c1724b838f6971b462e80148814af795a4654b',
    'evaluate_rule': '7d38dcfe79474dbd4a2595a94131b270c6edad45e6cbe9cf40b19975708aa887',
    'frexp_normal': 'e8e0d7bdd025c88330241717c69ff157f6eec850442833905a673b4f782788a0',
    'split_price': 'da3b17ed7e0b3b2ca1ee3ef04e8d506df98bd4c086b538a0c26a10a54242a4a7',
    'market_tail': '8a9f937a683d5e15e10a9e9bab96f6b55f9223054a7028d96ca328395eeca92d',
    'balanced': 'dba54b8adecd12ce47fcfd51a34fca219d9a3817b97030fe34b4bbb57065d43f',
    'solve_parts': 'cf18fa11644645b6e6da4ef311527e2caf0a75b5de1543fc6663ccc44b620bfe',
    'balanced_parts': '0661895262781efb8f308524a836eb0226ea329114e90ff45d271de26d99ddb9',
}
FMA_BODY_HASH = '0594d16475d930580c8097c79c0cb1dc819b28dd3bdb21e325d2e212ef2cb1b6'
CONSTANTS_HASH = '498b84a03308000fd71948ac554b4ae59cd914b9ff03e811aad735034c03e509'
# Hash of the previous constants source with only its M_COEFF declaration
# removed. Restoring the two degree types below proves all other bytes,
# including all RULE1/2/3 quadrature atoms and weights, remain unchanged.
PRE_COMPACTION_CONSTANTS_WITHOUT_MILLS_HASH = '1e22d4bec88503d4cf604f5d7665e2b781d4cb4ac56a59cf8cea5c52c4010ad4'
CENTRAL_FILE_HASH = 'a3a8bb20833fe25c4731c488e38503123b15747b9a3e1f61a655d535027e770b'
# The self-contained AS1 proof binds the current dispatcher and constants
# directly. With --reference-root also replay the historical seed bridge.
LIVE_SMALL = '43d015d5b85fffe2ece1321b96a040777f315232a2868159e8996b4888c08c46'
LIVE_MARKET = '3c1ee2738234bf53e7665b6986b8e8df2ecd565eab30aef0d80adcb8e831d088'
LIVE_CONSTANTS = '9d57533fdcf9ba086b0eec1940d20106a0ceecbcce709aeb76a3e46a0a3dbb3b'
SMALL_FILE_HASHES = {
    'd0_cubic_inverse_compact_mills': '711bde18c91e67c18645581e61ce2b3a3fce95b79794281b783537a4aa19b7af',
}


def represented_coefficients():
    return list(COEFFICIENTS)


def bernstein_bounds(p, lo, hi):
    """Exact power-to-Bernstein conversion on a closed rational interval."""
    n=len(p)-1; width=hi-lo
    shifted=[width**j * sum((p[i]*math.comb(i,j)*lo**(i-j)
                for i in range(j,n+1)),F(0)) for j in range(n+1)]
    bern=[sum((shifted[j]*F(math.comb(k,j),math.comb(n,j))
               for j in range(k+1)),F(0)) for k in range(n+1)]
    return min(bern),max(bern)


def source_q_bound():
    """Bound reached source q, including every slope rounding before Horner.

    Let T=a²/(4*y), B=y-T+z. Then max_z 4*T*z/B² = T/(y-T).
    The seed ledger in verify_as1_tail.py checks y>56, a<=10 is the
    dispatcher limit. Rounding A, 1/y and their product costs <4u;
    B is within 3u (T/(y-T) < 1/120), inv within 5u. All products
    are normal even for the smallest allowed a. Include three further
    product roundings. The extra margin ensures the fit domain.
    """
    ratio=F(25,56**2-25)
    computed=ratio*(1+4*U)*(1+5*U)**2*(1+U)**3
    assert computed<FIT_MAX
    return {'status':'exact_rational_seed_and_operation_bound',
        'real_maximum_t_squared_over_k':str(ratio),
        'rounded_source_q_upper':str(computed),
        'certified_fit_domain_upper':str(FIT_MAX),
        'normality_assumption':'AS1 seed y>56, RN(1e-100)<=a<=10, h<=55 and positive normal atoms.'}


def approximation_table(cells=256):
    """Exact represented polynomial minus the Taylor-20 alternating series.

    A(q)=integral_0^1 1/(1+q*x²) dx. The finite geometric identity
    proves |A(q)-sum_0^20 (-q)^j/(2j+1)| <= q^21/43 for q>=0.
    Bernstein basis functions are nonnegative and sum to one, so coefficient
    hulls enclose every real point. No floating samples enter this certificate.
    """
    p=[F(0)]*(SERIES_DEGREE+1)
    for j,c in enumerate(COEFFICIENTS):p[j]+=c
    for j in range(SERIES_DEGREE+1):p[j]-=F((-1)**j,2*j+1)
    cuts=sorted(set([PROOF_MAX*F(j,cells) for j in range(cells+1)]+[FIT_MAX]))
    rows=[];prefix=F(0)
    for lo,hi in zip(cuts,cuts[1:]):
        lower,upper=bernstein_bounds(p,lo,hi)
        rem=hi**(SERIES_DEGREE+1)/(2*SERIES_DEGREE+3)
        error=max(abs(lower),abs(upper))+rem
        prefix=max(prefix,error)
        rows.append({'lo':str(lo),'hi':str(hi),'error_upper':str(error),
                     'prefix_error_upper':str(prefix)})
    return rows


def polynomial_error_bound(qmax, table):
    qmax=F(qmax);assert 0<=qmax<=PROOF_MAX
    if qmax==0:return abs(COEFFICIENTS[0]-1)
    for row in table:
        if qmax<=F(row['hi']):return F(row['prefix_error_upper'])
    raise AssertionError('No enclosing q interval')


def horner_rounding_bound(qmax=FIT_MAX):
    """Four-FMA tail error, multiplied by q (before the shifted numerator)."""
    qmax=F(qmax);lo=hi=COEFFICIENTS[-1];error=F(0);stages=[]
    for c in COEFFICIENTS[-2:0:-1]:
        products=[lo*0,lo*qmax,hi*0,hi*qmax]
        lo,hi=min(products)+c,max(products)+c
        propagated=error*qmax
        error=propagated+U*(max(abs(lo),abs(hi))+propagated)
        stages.append({'exact_stage_lo':str(lo),'exact_stage_hi':str(hi),
                       'absolute_rounding_error_upper':str(error)})
        # Every stage stays safely normal; underflow/overflow are unreachable.
        assert min(abs(lo),abs(hi))>F(1,100) and lo*hi>0
    return qmax*error,stages


def verify_source(path, reference_root=None):
    # Fail closed on the whole arithmetic bodies, including slope's rounding
    # sequence and balanced's h/t construction and range guards. Only comments
    # and whitespace are ignored; matching coefficients alone is insufficient.
    central_bytes=path.read_bytes()
    actual_central_hash=hashlib.sha256(central_bytes).hexdigest()
    central_bridge=None
    if actual_central_hash!=CENTRAL_FILE_HASH:
        import central_expansion
        central_bytes=central_expansion.restore_central_source(central_bytes.decode()).encode()
        central_bridge={
            'status':'exact_reviewed_central_source_bridge',
            'scope':'Only non-AS1 edits were restored; deferred central normal/conversion degree reductions and the expanded domain are verified separately by verify_central_expansion.py.',
            'bridge_module_sha256':hashlib.sha256(Path(central_expansion.__file__).read_bytes()).hexdigest(),
        }
    got=hashlib.sha256(central_bytes).hexdigest()
    assert got==CENTRAL_FILE_HASH,('whole central source binding',got,CENTRAL_FILE_HASH)
    small_bytes=(path.parent.parent/'small.rs').read_bytes()
    constants_bytes=(path.parent/'constants.rs').read_bytes()
    actual_source_hashes={
        'src/experimental/small/central.rs':actual_central_hash,
        'src/experimental/small.rs':hashlib.sha256(small_bytes).hexdigest(),
        'src/experimental/small/constants.rs':hashlib.sha256(constants_bytes).hexdigest(),
    }
    seed_bridge=None
    market_hash = hashlib.sha256((path.parent.parent/'market.rs').read_bytes()).hexdigest()
    assert market_hash == LIVE_MARKET, 'review the scaled market entry point'
    actual_source_hashes['src/experimental/market.rs'] = market_hash
    live = (hashlib.sha256(small_bytes).hexdigest() == LIVE_SMALL and
            hashlib.sha256(constants_bytes).hexdigest() == LIVE_CONSTANTS)
    if live and reference_root is None:
        seed_bridge = {'status':'exact_live_dispatch_and_constants_binding',
                       'scope':'AS1 only, not the unrelated rank seeds.'}
    elif hashlib.sha256(small_bytes).hexdigest() not in SMALL_FILE_HASHES.values():
        # This bridge establishes unchanged AS1 arithmetic, quadrature atoms,
        # FMA provider and dispatch assumptions. It makes no accuracy claim
        # for the changed rank approximation; verify_direct_d.py proves that.
        import seed_reduction
        assert reference_root is not None, 'Reduced seeds require --reference-root PATH'
        canonical_small,canonical_constants,_=seed_reduction.restore_and_validate(
            small_bytes.decode(),constants_bytes.decode(),
            (reference_root/'src/small/constants.rs').read_text())
        small_bytes,constants_bytes=canonical_small.encode(),canonical_constants.encode()
        seed_bridge={
            'status':'exact_regeneration_and_reviewed_baseline_source_bridge',
            'scope':'Unchanged AS1 helper, quadrature, FMA provider and dispatcher assumptions only; reduced seed accuracy is verified separately by verify_direct_d.py.',
            'reference_constants_sha256':seed_reduction.REFERENCE_CONSTANTS_SHA256,
            'bridge_module_sha256':hashlib.sha256(Path(seed_reduction.__file__).read_bytes()).hexdigest(),
        }
    got=hashlib.sha256(small_bytes).hexdigest()
    assert got in SMALL_FILE_HASHES.values() or (live and got == LIVE_SMALL), (
        'whole FMA-provider source binding',got)
    text=re.sub(r'/\*.*?\*/|//[^\n]*','',central_bytes.decode(),flags=re.S)
    for name,want in ARITHMETIC_HASHES.items():
        start=text.index('fn '+name+('<' if name=='evaluate_rule' else '('));at=text.index('{',start);depth=1;end=at+1
        while depth:
            depth+=(text[end]=='{')-(text[end]=='}');end+=1
        body=re.sub(r'\s+','',text[start:end])
        got=hashlib.sha256(body.encode()).hexdigest()
        assert got==want,(name,got,want)
    # The source's fma name must implement the explicit correctly rounded
    # mul_add modeled here; matching only its callers cannot establish that.
    helpers=re.sub(r'/\*.*?\*/|//[^\n]*','',small_bytes.decode(),flags=re.S)
    start=helpers.index('fn fma(');at=helpers.index('{',start);depth=1;end=at+1
    while depth:
        depth+=(helpers[end]=='{')-(helpers[end]=='}');end+=1
    got=hashlib.sha256(re.sub(r'\s+','',helpers[start:end]).encode()).hexdigest()
    assert got==FMA_BODY_HASH,('fma helper',got,FMA_BODY_HASH)
    constants=constants_bytes
    got=hashlib.sha256(constants).hexdigest()
    assert got==CONSTANTS_HASH or (live and got==LIVE_CONSTANTS), ('quadrature constants',got)
    # Close the declared atom-normality premise as well as binding its bits.
    # With source a>=RN1e-100 and h<=55, t>2^-341. These positive atoms,
    # below2^30, keep every intermediate in the q formula finite and normal;
    # the smallest q exceeds2^-800, including the elementary roundings.
    constants=constants.decode()
    # This structural check supplements the new whole-file binding. It uses
    # the old source as authority rather than accepting regenerated constants.
    assert constants.count('mills_degree: [u8; 44]')==1
    if live and reference_root is None:
        assert constants.count('upper_degrees: [u8; 32]')==1
    else:
        assert constants.count('upper_degrees: [[u8; 32]; 6]')==1
        restored=constants.replace('mills_degree: [u8; 44]','mills_degree: [usize; 44]')
        restored=restored.replace('upper_degrees: [[u8; 32]; 6]','upper_degrees: [[usize; 32]; 6]')
        got=hashlib.sha256(restored.encode()).hexdigest()
        assert got==PRE_COMPACTION_CONSTANTS_WITHOUT_MILLS_HASH,('unchanged non-Mills constants',got)
    for name in ['RULE1','RULE2','RULE3']:
        section=constants.split('static '+name+':',1)[1].split('=',1)[1].split('];',1)[0]
        bits=re.findall(r'f64::from_bits\((0x[0-9a-f]+)\)',section)
        assert len(bits)%4==0 and bits,('quadrature layout',name)
        atoms=[F.from_float(struct.unpack('>d',struct.pack('>Q',int(v,16)))[0]) for v in bits[::4]]
        assert all(F(1,2**50)<z<F(2**30) for z in atoms),('quadrature normality',name)
    return {'central_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
            'actual_source_sha256':actual_source_hashes,'seed_approximation_source_bridge':seed_bridge,
            'central_expansion_source_bridge':central_bridge}


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--output',type=Path);ap.add_argument('--central',type=Path,default=Path(__file__).resolve().parents[1]/'src/experimental/small/central.rs');ap.add_argument('--cells',type=int,default=256)
    ap.add_argument('--reference-root',type=Path,help='Archived implied-black-volatility repository; optional replay of the reduced seed source bridge')
    args=ap.parse_args()
    if not args.central.is_file():ap.error('central source not found; pass --central PATH')
    source_binding=verify_source(args.central,args.reference_root)
    table=approximation_table(args.cells);fit_error=polynomial_error_bound(FIT_MAX,table)
    rounding,stages=horner_rounding_bound();result={
        'status':'exact_rational_uniform_polynomial_and_four_FMA_tail_certificate',
        'scope':'atan helper only; full source AS1 rho composition is separate; no exact-minimax assertion.',
        'coefficient_bits_ascending':[f'0x{x:016x}' for x in BITS],
        'rounded_coefficients_exact':[str(c) for c in COEFFICIENTS],
        'source_q_bound':source_q_bound(),'proof_hull_domain':['0',str(PROOF_MAX)],
        'series_degree':SERIES_DEGREE,'Bernstein_cells':len(table),
        'fit_domain_rounded_coefficient_approximation_error_upper':str(fit_error),
        'fit_domain_rounded_coefficient_approximation_error_upper_float':float(fit_error),
        'fit_domain_four_FMA_tail_rounding_error_upper':str(rounding),
        'fit_domain_four_FMA_tail_rounding_error_upper_float':float(rounding),
        'fit_domain_total_atan_error_upper':str(fit_error+rounding),
        'fit_domain_total_atan_error_upper_float':float(fit_error+rounding),
        'rounded_Horner_stages':stages,'approximation_prefix_table':table,
        'checker_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'arithmetic_body_sha256':ARITHMETIC_HASHES,
        'source_fma_body_sha256':FMA_BODY_HASH,
        'source_constants_sha256':source_binding['actual_source_sha256']['src/experimental/small/constants.rs'],
        'pre_compaction_non_mills_constants_sha256':PRE_COMPACTION_CONSTANTS_WITHOUT_MILLS_HASH,
        'required_central_file_sha256':CENTRAL_FILE_HASH,
        'supported_small_file_sha256':SMALL_FILE_HASHES,
        **source_binding}
    if args.output:args.output.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ['rounded_coefficients_exact','rounded_Horner_stages','approximation_prefix_table','source_q_bound']},indent=2))
if __name__=='__main__':main()
