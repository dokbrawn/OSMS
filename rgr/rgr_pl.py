import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from rgr import (
    GOLD_LENGTH, GOLD_X_INIT, GOLD_Y_INIT, _step_lfsr, ascii_encode,
    compute_crc, generate_gold_sequence, modulate_bits, embed_signal, correlate_sync,
)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--sequence", choices=("gold", "msequence"), default="gold")
    parser.add_argument("--no-show", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    n = 8
    trials = 300
    tx_dbm = 23
    noise_dbm = -100
    rng = np.random.default_rng(42)
    if args.sequence == "msequence":
        x = _step_lfsr((2, 4), GOLD_X_INIT, GOLD_LENGTH)
        y = _step_lfsr((2, 4), GOLD_Y_INIT, GOLD_LENGTH)
        gold = [a ^ b for a, b in zip(x, y)]
    else:
        gold = generate_gold_sequence()
    rand = rng.integers(0, 2, len(gold)).tolist()
    data = ascii_encode('Timur Anisimov')
    payload = data + compute_crc(data)
    sequences = [gold, rand]
    signals = [modulate_bits(seq + payload, n) for seq in sequences]
    offset = len(signals[0]) // 2
    buffers = [embed_signal(signal, offset) for signal in signals]
    losses = np.arange(40, 151, 10)
    results = np.zeros((len(losses), 2, 3))

    print('ПСП: ', ''.join(map(str, gold)))
    print('RAND:', ''.join(map(str, rand)))

    for i, pl in enumerate(losses):
        amplitude = 10 ** ((tx_dbm - pl - noise_dbm) / 20)
        for _ in range(trials):
            noise = rng.normal(0, 1, len(buffers[0]))
            for j in range(2):
                rx = amplitude * buffers[j] + noise
                start, corr = correlate_sync(rx, sequences[j], n, max_offset=len(signals[j]))
                results[i, j] += [corr[offset], corr[start], start == offset]
        results[i] /= trials
        print(f'PL={pl} дБ: ПСП={results[i, 0, 0]:.4f}, RAND={results[i, 1, 0]:.4f}')

    out = args.output or Path('plots_pl' if args.sequence == 'gold' else 'plots_pl_msequence')
    out.mkdir(parents=True, exist_ok=True)
    np.savetxt(out / 'results.csv', np.column_stack((losses, results.reshape(-1, 6))),
               delimiter=',', fmt='%.6f', comments='',
               header='PL_dB,PSP_true,PSP_max,PSP_success,RAND_true,RAND_max,RAND_success')

    titles = ['Корреляция в истинном начале пакета', 'Максимум нормированной корреляции',
              'Вероятность точной синхронизации']
    filenames = ['01_true_peak.png', '02_max_peak.png', '03_sync_probability.png']
    for k in range(3):
        plt.figure(figsize=(9, 5))
        plt.plot(losses, results[:, 0, k], 'o-', label='ПСП')
        plt.plot(losses, results[:, 1, k], 'o-', label='RAND')
        plt.xlabel('PL, дБ')
        plt.ylabel(titles[k])
        plt.xticks(losses)
        plt.ylim(-0.1 if k == 0 else 0, 1.05)
        plt.grid(alpha=0.3)
        plt.legend()
        plt.tight_layout()
        plt.savefig(out / filenames[k], dpi=150)
    if not args.no_show:
        plt.show()
    plt.close('all')


if __name__ == '__main__':
    main()
