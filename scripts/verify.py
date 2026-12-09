import csv
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'rgr'))
import rgr


def poly_remainder(value, polynomial):
    while value.bit_length() >= polynomial.bit_length():
        value ^= polynomial << (value.bit_length() - polynomial.bit_length())
    return value


def lfsr(initial, mask, length):
    state = int(initial, 2)
    bits = []
    for _ in range(length):
        bits.append(state & 1)
        state = (state >> 1) | (((state & mask).bit_count() & 1) << 4)
    return bits, state


def sequence(x, y, mask_x):
    a, _ = lfsr(x, mask_x, 31)
    b, _ = lfsr(y, 0b01001, 31)
    return np.bitwise_xor(a, b)


def period(initial, mask):
    start = int(initial, 2)
    state = start
    for k in range(1, 33):
        state = (state >> 1) | (((state & mask).bit_count() & 1) << 4)
        if state == start:
            return k
    raise AssertionError('No period found')


def circular(a, b):
    x, y = 2*np.asarray(a, dtype=int)-1, 2*np.asarray(b, dtype=int)-1
    return np.array([int(x @ np.roll(y, k)) for k in range(len(x))])


def verify_gold(binary):
    assert period('00001', 0b00011) == 21
    assert period('00010', 0b00011) == 21
    for state, mask in [('00001', 0b10111), ('00010', 0b10111), ('01000', 0b01001), ('00011', 0b01001)]:
        assert period(state, mask) == 31
    m1, _ = lfsr('00001', 0b10111, 31)
    m2, _ = lfsr('01000', 0b01001, 31)
    for m in (m1, m2):
        assert set(circular(m, m)[1:]) == {-1}
    assert set(circular(m1, m2)) == {-9, -1, 7}
    results = []
    for args, mask in [([], 0b00011), (['--corrected'], 0b10111)]:
        out = subprocess.check_output([str(binary), *args], text=True)
        a = sequence('00001', '01000', mask)
        b = sequence('00010', '00011', mask)
        expected = circular(a, a)
        actual = re.findall(r'^\s*\d+\s*\|\s*([01]{31})\s*\|\s*(-?\d+)/31', out, re.M)
        assert len(actual) == 31
        assert [int(v) for _, v in actual] == expected.tolist()
        for k, (bits, _) in enumerate(actual):
            assert bits == ''.join(map(str, np.roll(a, k)))
        assert f'Gold sequence 1: {"".join(map(str, a))}' in out
        assert f'Gold sequence 2: {"".join(map(str, b))}' in out
        assert f'Cross-correlation: {circular(a,b)[0]}/31' in out
        results.append(expected)
    assert np.array_equal(sequence('00001', '01000', 0b10111), rgr.generate_gold_sequence())
    print('Practice 4: both C++ modes, 62 cyclic shifts, cross-correlation, periods, preferred pair, RGR sequence: PASS')
    return results


def verify_crc(binary):
    output = subprocess.check_output([str(binary)], text=True)
    assert output.count('остаток приёмника = 0000000') == 2
    assert 'обнаружено = 257, не обнаружено = 0' in output
    polynomial = 0b10111111
    assert poly_remainder(int('100100000', 2), 0b1101) == 1
    report = (ROOT / 'practice-5/report/listings/verification.txt').read_text()
    for n, data, crc in re.findall(r'N = (\d+)\n([01]+)\nCRC = ([01]+)', report):
        assert len(data) == int(n)
        assert poly_remainder(int(data, 2) << 7, polynomial) == int(crc, 2)
        assert poly_remainder(int(data+crc, 2), polynomial) == 0
        assert rgr.compute_crc(list(map(int, data))) == list(map(int, crc))
        for i in range(len(data+crc)):
            assert poly_remainder(int(data+crc, 2) ^ (1 << i), polynomial) != 0
    assert (ROOT/'practice-5/lab5.c').read_bytes() == (ROOT/'practice-5/report/listings/lab5.c').read_bytes()
    print('Practice 5: both packet lengths, 257 C single-bit errors, independent polynomial division and report source: PASS')


def verify_rgr():
    msg = 'Timur Anisimov'
    data = rgr.ascii_encode(msg)
    assert len(data) == 112 and rgr.ascii_decode(data) == msg
    crc = rgr.compute_crc(data)
    assert crc == [1, 0, 1, 1, 0, 1, 0]
    for i in range(len(data+crc)):
        bad = data+crc
        bad[i] ^= 1
        assert not rgr.verify_crc(bad)
    gold = rgr.generate_gold_sequence()
    assert sum(gold) == 16
    samples = rgr.modulate_bits(gold, 8) * 8 + 4
    assert rgr.estimate_threshold(samples, gold, 8) == 8
    assert rgr.demodulate_samples(samples, 31, 8, 8) == gold
    count = 0
    for n in (2, 4, 8, 10, 16):
        for offset in (0, 150*n//2, 150*n):
            result = rgr.run_rgr(name=msg, offset=offset, sigma=0, n_samples=n, plots_dir=None)
            assert result['detected_offset'] == offset
            assert result['crc_ok'] and result['decoded_text'] == msg and result['bit_errors'] == 0
            count += 1
    result = rgr.run_rgr(plots_dir=None)
    assert result['detected_offset'] == 600
    assert result['crc_ok'] and result['decoded_text'] == msg and result['bit_errors'] == 0
    assert 0.45 < result['threshold'] < 0.55
    rx = np.random.default_rng(42).normal(size=500)
    template = rgr.modulate_bits(gold, 8)
    _, scores = rgr.correlate_sync(rx, gold, 8)
    direct = [np.corrcoef(rx[k:k+len(template)], template)[0,1] for k in range(len(scores))]
    assert np.allclose(scores, direct, atol=1e-12)
    print(f'RGR: CRC of ASCII message, all 119 single-bit errors, {count} noiseless cases, default AWGN run, adaptive threshold and independent Pearson correlation: PASS')
    for folder in ('plots_pl', 'plots_pl_msequence'):
        with (ROOT / 'rgr' / folder / 'results.csv').open() as f:
            rows = list(csv.DictReader(f))
        assert [int(float(r['PL_dB'])) for r in rows] == list(range(40,151,10))
        assert all(0 <= float(r[k]) <= 1 for r in rows for k in ('PSP_success','RAND_success'))
    print('PL: both stored CSV files contain 11 PL levels and valid success rates: PASS')


def main():
    with tempfile.TemporaryDirectory() as d:
        gold, crc = Path(d)/'gold', Path(d)/'lab5'
        subprocess.run(['g++','-std=c++17','-O2','-Wall','-Wextra','-Wpedantic','-Werror',str(ROOT/'practice-4/gold.cpp'),'-o',str(gold)],check=True)
        subprocess.run(['gcc','-std=c11','-O2','-Wall','-Wextra','-Wpedantic','-Werror',str(ROOT/'practice-5/lab5.c'),'-o',str(crc)],check=True)
        verify_gold(gold)
        verify_crc(crc)
        verify_rgr()
    print('All checks passed. MATLAB is not part of this test.')


if __name__ == '__main__':
    main()
