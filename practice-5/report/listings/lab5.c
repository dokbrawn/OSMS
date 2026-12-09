#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const uint8_t POLY_V1[] = {1, 0, 1, 1, 1, 1, 1, 1};

static void crc_remainder(
    const uint8_t *buf, size_t len,
    const uint8_t *poly, size_t poly_len,
    uint8_t *rem
) {
    size_t r = poly_len - 1;
    uint8_t *work = malloc(len);
    assert(work != NULL);
    memcpy(work, buf, len);
    for (size_t i = 0; i <= len - poly_len; i++) {
        if (work[i]) {
            for (size_t j = 0; j < poly_len; j++) {
                work[i + j] ^= poly[j];
            }
        }
    }
    memcpy(rem, work + len - r, r);
    free(work);
}

static int has_error(const uint8_t *rem, size_t r) {
    for (size_t i = 0; i < r; i++) {
        if (rem[i]) return 1;
    }
    return 0;
}

static void print_bits(const uint8_t *bits, size_t len) {
    for (size_t i = 0; i < len; i++) putchar('0' + bits[i]);
}

static void build_and_check(
    size_t n, const uint8_t *poly, size_t poly_len,
    uint8_t *packet, uint8_t *crc
) {
    size_t r = poly_len - 1;
    for (size_t i = 0; i < n; i++) packet[i] = (uint8_t)(rand() & 1);
    memset(packet + n, 0, r);
    crc_remainder(packet, n + r, poly, poly_len, crc);
    memcpy(packet + n, crc, r);

    uint8_t rx_rem[16];
    crc_remainder(packet, n + r, poly, poly_len, rx_rem);
    int err = has_error(rx_rem, r);
    assert(!err);

    printf("N = %zu бит | CRC = ", n);
    print_bits(crc, r);
    printf(" | остаток приёмника = ");
    print_bits(rx_rem, r);
    printf(" | %s\n", err ? "ошибка обнаружена" : "ошибок нет");
}

int main(void) {
    const uint8_t ex_poly[] = {1, 1, 0, 1};
    const uint8_t ex_in[] = {1, 0, 0, 1, 0, 0, 0, 0, 0};
    uint8_t ex_rem[3];
    crc_remainder(ex_in, sizeof(ex_in), ex_poly, sizeof(ex_poly), ex_rem);
    assert(ex_rem[0] == 0 && ex_rem[1] == 0 && ex_rem[2] == 1);

    srand(1);
    size_t poly_len = sizeof(POLY_V1);
    size_t r = poly_len - 1;

    uint8_t pkt21[21 + 7], crc21[7];
    build_and_check(21, POLY_V1, poly_len, pkt21, crc21);

    uint8_t pkt250[250 + 7], crc250[7];
    build_and_check(250, POLY_V1, poly_len, pkt250, crc250);

    size_t total = 250 + r;
    size_t detected = 0, missed = 0;
    uint8_t rem[7];
    for (size_t i = 0; i < total; i++) {
        pkt250[i] ^= 1;
        crc_remainder(pkt250, total, POLY_V1, poly_len, rem);
        if (has_error(rem, r)) detected++;
        else missed++;
        pkt250[i] ^= 1;
    }
    assert(detected == total && missed == 0);
    printf("Искажение по 1 биту (%zu итераций): обнаружено = %zu, не обнаружено = %zu\n",
           total, detected, missed);
    return 0;
}
