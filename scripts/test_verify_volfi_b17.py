import statistics
import struct
import unittest

from flint import arb, ctx

from verify_volfi_b17 import binary64, rho_ball


class VolfiCertificateTests(unittest.TestCase):
    def setUp(self):
        ctx.prec = 256

    def test_binary64_is_exact_at_both_exponent_extremes(self):
        for bits, exact in [
            ("0000000000000001", arb(2) ** -1074),
            ("7fefffffffffffff", (2 - arb(2) ** -52) * arb(2) ** 1023),
        ]:
            decoded = binary64(bits)
            self.assertTrue(decoded.is_exact())
            self.assertEqual(decoded, exact)

    def test_certifies_and_rejects_concrete_outputs(self):
        def bits(value):
            return struct.pack(">d", value).hex()

        h, b = arb(0), arb(1) / 4
        s = 2 * statistics.NormalDist().inv_cdf(0.625)
        self.assertTrue(rho_ball(h, b, binary64(bits(s))) < 1)
        self.assertTrue(rho_ball(h, b, binary64(bits(s + 1e-12))) > 1)

    def test_retained_b17final_counterexample(self):
        row = ("3f705187b2c77b94", "3fc97ca9a5e6fb7e", "3fe04e386be0362d")
        ratio = rho_ball(*map(binary64, row))
        self.assertTrue(ratio > arb("1.0868888"))
        self.assertTrue(ratio < arb("1.0868889"))

    def test_cannot_certify_nonpositive_inputs_or_unbracketed_output(self):
        with self.assertRaises(ValueError):
            rho_ball(arb(1), arb(0), arb(1))
        with self.assertRaises(ValueError):
            rho_ball(arb(0), arb(1) / 4, arb(100))


if __name__ == "__main__":
    unittest.main()
