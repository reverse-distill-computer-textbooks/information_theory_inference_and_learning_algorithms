"""Recover byte symbols from explicitly labeled XOR packets; no wire protocol."""


def repair(symbols: list[int], mask: int) -> int:
    if not 1 <= len(symbols) <= 32 or not 0 < mask < 1 << len(symbols):
        raise ValueError("invalid selection mask")
    payload = 0
    for i, b in enumerate(symbols):
        if not 0 <= b < 256:
            raise ValueError("symbols must be bytes")
        if mask & (1 << i):
            payload ^= b
    return payload


def recover(width: int, received: list[tuple[int, int]]) -> tuple[str, list[int] | None]:
    """Solve over GF(2), applying the same row operations to each RHS bit."""
    if not 1 <= width <= 32:
        raise ValueError("teaching decoder supports 1–32 symbols")
    rows = [None] * width
    for mask, payload in received:
        if not 0 < mask < (1 << width) or not 0 <= payload < 256:
            raise ValueError("invalid packet")
        while mask:
            p = mask.bit_length() - 1
            if rows[p] is None:
                rows[p] = mask, payload
                break
            pivot_mask, pivot_payload = rows[p]
            mask ^= pivot_mask
            payload ^= pivot_payload
        else:
            if payload:
                return "inconsistent", None
    if any(row is None for row in rows):
        return "need more", None
    result = []
    for i, (mask, payload) in enumerate(rows):
        for j, known in enumerate(result):
            if mask & (1 << j):
                payload ^= known
        result.append(payload)
    return "recovered", result


if __name__ == "__main__":
    source = [0x42, 0x91, 0x2f]
    packets = [(mask, repair(source, mask)) for mask in (0b011, 0b101, 0b111)]
    print(recover(3, packets[:2])[0])
    status, recovered = recover(3, packets)
    print(status, " ".join(f"{b:02x}" for b in recovered))
