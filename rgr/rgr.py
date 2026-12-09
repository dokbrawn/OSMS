import math
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

CRC_POLY: tuple[int, ...] = (1, 0, 1, 1, 1, 1, 1, 1)

GOLD_LENGTH = 31
GOLD_X_INIT: tuple[int, ...] = (0, 0, 0, 0, 1)
GOLD_Y_INIT: tuple[int, ...] = (0, 1, 0, 0, 0)

GOLD_X_TAPS: tuple[int, ...] = (0, 2, 3, 4)
GOLD_Y_TAPS: tuple[int, ...] = (1, 4)


def _validate_bits(bits: list[int] | tuple[int, ...], label: str = "Биты") -> None:
    if any(bit not in (0, 1) for bit in bits):
        raise ValueError(f"{label} должны содержать только 0 и 1")


def ascii_encode(text: str) -> list[int]:
    if not isinstance(text, str) or not text or not text.isascii():
        raise ValueError("Ожидается непустая строка из ASCII-символов")
    return [
        (byte >> shift) & 1
        for byte in text.encode("ascii")
        for shift in range(7, -1, -1)
    ]


def ascii_decode(bits: list[int]) -> str:
    if not bits or len(bits) % 8 != 0:
        raise ValueError("Длина битового массива должна быть положительной и кратной 8")
    _validate_bits(bits, "Декодируемые биты")
    raw = bytes(
        sum(bit << (7 - index) for index, bit in enumerate(bits[start : start + 8]))
        for start in range(0, len(bits), 8)
    )
    return raw.decode("ascii")


def _validate_crc_poly(poly: list[int] | tuple[int, ...]) -> None:
    if len(poly) < 2 or poly[0] != 1 or poly[-1] != 1:
        raise ValueError("CRC-полином должен иметь степень >= 1 и старший/младший коэффициенты 1")
    _validate_bits(poly, "Коэффициенты CRC-полинома")


def _crc_remainder(buf: list[int], poly: list[int] | tuple[int, ...]) -> list[int]:
    _validate_crc_poly(poly)
    _validate_bits(buf, "Входные биты CRC")
    degree = len(poly) - 1
    if len(buf) < degree:
        raise ValueError("Пакет слишком короткий для вычисления остатка CRC")

    work = list(buf)
    for index in range(len(work) - degree):
        if work[index] == 1:
            for offset, coefficient in enumerate(poly):
                work[index + offset] ^= coefficient
    return work[-degree:]


def compute_crc(
    bits: list[int], poly: list[int] | tuple[int, ...] = CRC_POLY
) -> list[int]:
    _validate_bits(bits, "Исходные биты")
    _validate_crc_poly(poly)
    degree = len(poly) - 1
    return _crc_remainder(list(bits) + [0] * degree, poly)


def verify_crc(
    bits_with_crc: list[int], poly: list[int] | tuple[int, ...] = CRC_POLY
) -> bool:
    _validate_crc_poly(poly)
    if len(bits_with_crc) < len(poly):
        return False
    _validate_bits(bits_with_crc, "Принятые биты CRC")
    return not any(_crc_remainder(bits_with_crc, poly))


def _step_lfsr(
    taps: tuple[int, ...], init: tuple[int, ...], length: int
) -> list[int]:
    if length <= 0:
        raise ValueError("Длина последовательности должна быть положительной")
    if len(init) != 5 or not taps or any(tap < 0 or tap >= 5 for tap in taps):
        raise ValueError("Для генератора Голда требуется 5-разрядный регистр и корректные отводы")
    _validate_bits(init, "Начальное состояние регистра")
    if not any(init):
        raise ValueError("Начальное состояние LFSR не может состоять из нулей")

    state = list(init)
    output: list[int] = []
    for _ in range(length):
        output.append(state[-1])
        feedback = 0
        for tap in taps:
            feedback ^= state[tap]
        state = [feedback] + state[:-1]
    return output


def generate_gold_sequence(length: int = GOLD_LENGTH) -> list[int]:
    if length <= 0:
        raise ValueError("Длина последовательности Голда должна быть положительной")
    x_seq = _step_lfsr(GOLD_X_TAPS, GOLD_X_INIT, length)
    y_seq = _step_lfsr(GOLD_Y_TAPS, GOLD_Y_INIT, length)
    return [x_bit ^ y_bit for x_bit, y_bit in zip(x_seq, y_seq)]


def modulate_bits(bits: list[int], samples_per_bit: int = 8) -> np.ndarray:
    if samples_per_bit < 1 or not bits:
        raise ValueError("Некорректные биты или число отсчётов на бит")
    _validate_bits(bits, "Модулируемые биты")
    return np.repeat(np.asarray(bits, dtype=float), samples_per_bit)


def embed_signal(samples: np.ndarray, offset: int) -> np.ndarray:
    samples = np.asarray(samples, dtype=float)
    if samples.ndim != 1 or samples.size == 0:
        raise ValueError("Передаваемый сигнал должен быть непустым одномерным массивом")
    if not 0 <= offset <= len(samples):
        raise ValueError(f"Смещение должно находиться в диапазоне [0, {len(samples)}]")
    buffer = np.zeros(2 * len(samples), dtype=float)
    buffer[offset : offset + len(samples)] = samples
    return buffer


def add_awgn_noise(
    signal: np.ndarray,
    sigma: float,
    rng: np.random.Generator | None = None,
) -> np.ndarray:
    if not math.isfinite(sigma) or sigma < 0:
        raise ValueError("СКО шума должно быть конечным неотрицательным числом")
    signal = np.asarray(signal, dtype=float)
    if signal.ndim != 1 or signal.size == 0:
        raise ValueError("Сигнал для добавления шума должен быть непустым одномерным массивом")
    if rng is None:
        rng = np.random.default_rng()
    return signal + rng.normal(0.0, sigma, size=signal.shape)


def correlate_sync(
    received: np.ndarray,
    gold_bits: list[int],
    samples_per_bit: int = 8,
    max_offset: int | None = None,
) -> tuple[int, np.ndarray]:
    if samples_per_bit < 1 or not gold_bits:
        raise ValueError("Некорректные параметры коррелятора")
    _validate_bits(gold_bits, "Синхропоследовательность")

    received = np.asarray(received, dtype=float)
    if received.ndim != 1:
        raise ValueError("Принятый сигнал должен быть одномерным массивом")

    template = np.repeat(np.asarray(gold_bits, dtype=float), samples_per_bit)
    template -= template.mean()
    template_norm = float(np.linalg.norm(template))
    if template_norm == 0.0:
        raise ValueError("Синхропоследовательность не должна быть постоянной")
    window = template.size
    if received.size < window:
        raise ValueError("Принятый сигнал короче синхропоследовательности")

    raw = np.correlate(received, template, mode="valid")
    cum = np.concatenate(([0.0], np.cumsum(received)))
    cum_sq = np.concatenate(([0.0], np.cumsum(received**2)))
    window_sum = cum[window:] - cum[:-window]
    window_sq = cum_sq[window:] - cum_sq[:-window]
    window_energy = np.maximum(window_sq - window_sum**2 / window, 0.0)
    denominator = template_norm * np.sqrt(window_energy)
    scores = np.divide(raw, denominator, out=np.zeros_like(raw), where=denominator > 1e-9)
    if max_offset is None:
        search_scores = scores
    else:
        if not 0 <= max_offset < len(scores):
            raise ValueError(f"Максимальное смещение должно быть в диапазоне [0, {len(scores) - 1}]")
        search_scores = scores[: max_offset + 1]
    return int(np.argmax(search_scores)), scores


def estimate_threshold(
    aligned_samples: np.ndarray, gold_bits: list[int], samples_per_bit: int = 8
) -> float:
    """Порог P: середина между средними уровнями единиц и нулей в синхропоследовательности."""
    if samples_per_bit < 1 or not gold_bits:
        raise ValueError("Некорректные параметры оценки порога")
    gold = np.asarray(gold_bits, dtype=int)
    needed = len(gold) * samples_per_bit
    aligned_samples = np.asarray(aligned_samples, dtype=float)
    if aligned_samples.ndim != 1 or len(aligned_samples) < needed:
        raise ValueError("Недостаточно отсчётов для оценки порога")
    means = aligned_samples[:needed].reshape(len(gold), samples_per_bit).mean(axis=1)
    ones, zeros = means[gold == 1], means[gold == 0]
    if ones.size == 0 or zeros.size == 0:
        raise ValueError("В синхропоследовательности должны быть и нули, и единицы")
    return float((ones.mean() + zeros.mean()) / 2.0)


def demodulate_samples(
    aligned_samples: np.ndarray,
    total_bits: int,
    samples_per_bit: int,
    threshold: float,
) -> list[int]:
    if total_bits < 1 or samples_per_bit < 1 or not math.isfinite(threshold):
        raise ValueError("Некорректные параметры демодулятора")
    aligned_samples = np.asarray(aligned_samples, dtype=float)
    needed = total_bits * samples_per_bit
    if aligned_samples.ndim != 1 or len(aligned_samples) < needed:
        raise ValueError("Недостаточно отсчётов для демодуляции всех бит")
    blocks = aligned_samples[:needed].reshape(total_bits, samples_per_bit)
    return (blocks.mean(axis=1) > threshold).astype(int).tolist()


def compute_spectrum(
    signal: np.ndarray, fs: float = 1000.0
) -> tuple[np.ndarray, np.ndarray]:
    if not math.isfinite(fs) or fs <= 0:
        raise ValueError("Частота дискретизации fs должна быть конечной и положительной")
    signal = np.asarray(signal, dtype=float)
    if signal.ndim != 1 or signal.size == 0:
        raise ValueError("Сигнал для спектрального анализа должен быть непустым")
    frequencies = np.fft.rfftfreq(len(signal), d=1.0 / fs)
    amplitude = np.abs(np.fft.rfft(signal)) / len(signal)
    return frequencies, amplitude


def _render_plots(
    out_dir: Path,
    data: list[int],
    gold: list[int],
    frame: list[int],
    tx: np.ndarray,
    signal_buffer: np.ndarray,
    rx: np.ndarray,
    correlation: np.ndarray,
    offset: int,
    detected_offset: int,
    sigma: float,
    n_samples: int,
    fs: float,
    show_plots: bool,
) -> list[str]:
    out_dir.mkdir(parents=True, exist_ok=True)

    specs = [
        (
            "01_ascii_bits.png",
            f"ASCII-биты сообщения ({len(data)} бит)",
            "Индекс бита",
            "Бит",
            lambda ax: ax.step(range(len(data)), data, where="post"),
        ),
        (
            "02_frame_gold_data_crc.png",
            f"Кадр: Голд ({len(gold)}) + данные ({len(data)}) + CRC ({len(frame) - len(gold) - len(data)})",
            "Индекс бита",
            "Бит",
            lambda ax: (
                ax.step(range(len(frame)), frame, where="post"),
                ax.axvline(len(gold), color="tab:orange", ls="--", label="Конец Голда"),
                ax.axvline(len(gold) + len(data), color="tab:green", ls="--", label="Начало CRC"),
                ax.legend(loc="upper right"),
            ),
        ),
        (
            "03_tx_samples.png",
            f"Передаваемый сигнал (N={n_samples}, отсчётов={len(tx)})",
            "Отсчёт",
            "Амплитуда",
            lambda ax: ax.step(range(len(tx)), tx, where="post"),
        ),
        (
            "04_signal_buffer.png",
            f"Буфер сигнала (длина {len(signal_buffer)}, смещение={offset})",
            "Отсчёт",
            "Амплитуда",
            lambda ax: (
                ax.plot(signal_buffer, lw=1.0),
                ax.axvline(offset, color="tab:red", ls="--", label=f"смещение={offset}"),
                ax.legend(loc="upper right"),
            ),
        ),
        (
            "05_rx_noisy.png",
            f"Принятый сигнал с АБГШ (СКО={sigma})",
            "Отсчёт",
            "Амплитуда",
            lambda ax: ax.plot(rx, lw=0.8),
        ),
        (
            "06_correlation.png",
            "Нормированная корреляция с последовательностью Голда",
            "Смещение, отсчёты",
            "Нормированная корреляция",
            lambda ax: (
                ax.plot(correlation, lw=1.0),
                ax.axvline(detected_offset, color="tab:red", ls="--", label=f"Пик={detected_offset}"),
                ax.legend(loc="upper right"),
            ),
        ),
        (
            "07_spectra_tx_rx.png",
            "Спектры передаваемого и зашумлённого сигналов",
            "Частота, Гц",
            "Амплитуда",
            lambda ax: (
                ax.plot(*compute_spectrum(signal_buffer, fs), label="Передаваемый сигнал"),
                ax.plot(*compute_spectrum(rx, fs), alpha=0.75, label=f"Принятый сигнал (СКО={sigma})"),
                ax.legend(loc="upper right"),
            ),
        ),
        (
            "08_spectra_durations.png",
            "Спектры при коротком, среднем и длинном символе",
            "Частота, Гц",
            "Амплитуда",
            lambda ax: (
                [
                    ax.plot(
                        *compute_spectrum(modulate_bits(frame, duration), fs),
                        label=f"Длительность = {duration} отсчётов",
                    )
                    for duration in (n_samples // 2, n_samples, 2 * n_samples)
                ],
                ax.legend(loc="upper right"),
            ),
        ),
    ]

    figures = []
    for filename, title, xlabel, ylabel, draw in specs:
        figure, axis = plt.subplots(figsize=(10, 4))
        draw(axis)
        axis.set(title=title, xlabel=xlabel, ylabel=ylabel)
        axis.grid(True, alpha=0.3)
        figure.tight_layout()
        figures.append((out_dir / filename, figure))

    if show_plots:
        plt.show()

    saved_files: list[str] = []
    for path, figure in figures:
        figure.savefig(path, dpi=150)
        plt.close(figure)
        saved_files.append(str(path))
    return saved_files


def run_rgr(
    name: str = "Timur Anisimov",
    offset: int | None = None,
    sigma: float = 0.25,
    n_samples: int = 8,
    fs: float = 1000.0,
    plots_dir: str | None = "plots",
    seed: int = 42,
    show_plots: bool = False,
) -> dict[str, object]:
    if n_samples < 2:
        raise ValueError("Для сравнения N/2, N и 2N требуется N >= 2")
    if not math.isfinite(fs) or fs <= 0:
        raise ValueError("Частота дискретизации fs должна быть конечной и положительной")

    data = ascii_encode(name)
    crc = compute_crc(data, CRC_POLY)
    gold = generate_gold_sequence()
    frame = gold + data + crc

    tx = modulate_bits(frame, n_samples)
    if offset is None:
        offset = len(tx) // 2
    signal_buffer = embed_signal(tx, offset)
    rx = add_awgn_noise(signal_buffer, sigma, np.random.default_rng(seed))

    detected_offset, correlation = correlate_sync(
        rx, gold, n_samples, max_offset=len(tx)
    )

    crc_length = len(CRC_POLY) - 1
    threshold = float("nan")
    if len(rx) - detected_offset < len(tx):
        decoded_bits = [0] * len(frame)
        bit_errors = len(frame)
        crc_ok = False
        decoded_text = None
    else:
        threshold = estimate_threshold(rx[detected_offset:], gold, n_samples)
        decoded_bits = demodulate_samples(
            rx[detected_offset:], len(frame), n_samples, threshold
        )
        bit_errors = sum(expected != actual for expected, actual in zip(frame, decoded_bits))
        payload_with_crc = decoded_bits[len(gold) :]
        crc_ok = verify_crc(payload_with_crc, CRC_POLY)
        decoded_text = None
        if crc_ok:
            try:
                decoded_text = ascii_decode(payload_with_crc[:-crc_length])
            except (UnicodeDecodeError, ValueError):
                crc_ok = False

    plot_files = []
    if plots_dir is not None:
        plot_files = _render_plots(
            Path(plots_dir),
            data,
            gold,
            frame,
            tx,
            signal_buffer,
            rx,
            correlation,
            offset,
            detected_offset,
            sigma,
            n_samples,
            fs,
            show_plots,
        )

    return {
        "name": name,
        "L": len(data),
        "M": crc_length,
        "G": len(gold),
        "N": n_samples,
        "fs": fs,
        "offset": offset,
        "sigma": sigma,
        "detected_offset": detected_offset,
        "correlation_peak": float(correlation[detected_offset]),
        "threshold": threshold,
        "bit_errors": bit_errors,
        "crc_ok": crc_ok,
        "decoded_text": decoded_text,
        "data_bits": data,
        "crc_bits": crc,
        "gold_bits": gold,
        "frame_bits": frame,
        "plots": plot_files,
    }


def _prompt_int(
    prompt: str, default: int, minimum: int, maximum: int | None = None
) -> int:
    while True:
        raw = input(f"{prompt} [{default}]: ").strip()
        if not raw:
            return default
        try:
            value = int(raw)
        except ValueError:
            print("Введите целое число.")
            continue
        if value < minimum or (maximum is not None and value > maximum):
            upper = f" и не больше {maximum}" if maximum is not None else ""
            print(f"Значение должно быть не меньше {minimum}{upper}.")
            continue
        return value


def _prompt_float(prompt: str, default: float, minimum: float) -> float:
    while True:
        raw = input(f"{prompt} [{default}]: ").strip()
        if not raw:
            return default
        try:
            value = float(raw)
        except ValueError:
            print("Введите число.")
            continue
        if not math.isfinite(value) or value < minimum:
            print(f"Значение должно быть конечным числом не меньше {minimum}.")
            continue
        return value


def main() -> None:
    if "--batch" in sys.argv[1:]:
        result = run_rgr(show_plots=False)
    else:
        default_name = "Timur Anisimov"
        name = input(f"Имя и фамилия латиницей [{default_name}]: ").strip() or default_name
        data_length = len(ascii_encode(name))
        n_samples = _prompt_int("Число отсчётов на бит N", 8, 2)
        fs = _prompt_float("Частота дискретизации fs, Гц", 1000.0, 0.000001)
        frame_length = GOLD_LENGTH + data_length + len(CRC_POLY) - 1
        max_offset = n_samples * frame_length
        offset = _prompt_int("Смещение сигнала в отсчётах", max_offset // 2, 0, max_offset)
        sigma = _prompt_float("СКО шума", 0.25, 0.0)
        result = run_rgr(
            name=name,
            offset=offset,
            sigma=sigma,
            n_samples=n_samples,
            fs=fs,
            show_plots=True,
        )

    print(
        f"Входные данные: {result['name']} "
        f"(L={result['L']} бит, CRC={result['M']} бит, "
        f"Голд={result['G']} бит, N={result['N']}, fs={result['fs']} Гц)"
    )
    print(f"CRC-7: {''.join(map(str, result['crc_bits']))}")
    print(f"Синхропоследовательность Голда: {''.join(map(str, result['gold_bits']))}")
    print(
        f"Смещение задано={result['offset']}, найдено={result['detected_offset']}, "
        f"пик нормированной корреляции={result['correlation_peak']:.4f}"
    )
    print(f"Порог P (по синхропоследовательности)={result['threshold']:.4f}")
    print(
        f"Ошибок бит={result['bit_errors']}, "
        f"CRC пройдена={'Да' if result['crc_ok'] else 'Нет'}, "
        f"декодировано={result['decoded_text']!r}"
    )
    if result["plots"]:
        print(f"Графики ({len(result['plots'])}): {', '.join(result['plots'])}")


if __name__ == "__main__":
    main()
