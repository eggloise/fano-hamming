"""
Hamming (7,4) code as a cyclic code, drawn on the Fano plane.

Everything mathematical in the app lives in this file. The webpage only
draws pictures and calls the function `api` below.

Conventions
-----------
* A word of length 7 is a list of bits [c0, c1, ..., c6].
  It stands for the polynomial c0 + c1 x + ... + c6 x^6 in F2[x]/(x^7 - 1).
  "Bit i" always means the coefficient of x^i, so bits are numbered 0..6.
* A message is 4 bits [m0, m1, m2, m3], i.e. m(x) = m0 + m1 x + m2 x^2 + m3 x^3.
* The generator polynomial is g(x) = 1 + x + x^3.
* Encoding:  c(x) = m(x) g(x).
  The code is the set of multiples of g, which is the kernel of the map
  f -> f mod g. That map is well defined on F2[x]/(x^7 - 1) because
  g divides x^7 - 1 (checked in `g_divides_x7_minus_1`).
* Point labels: v_i = x^i mod g, written as 3 bits (constant term first).
  This gives exactly the table 100, 010, 001, 110, 011, 111, 101.
* Decoding: the syndrome is s(x) = r(x) mod g(x). If only bit i was flipped,
  r = c + x^i, so s = x^i mod g. The seven residues x^i mod g are the seven
  nonzero polynomials of degree < 3, all different, so s tells us i.

In the webpage this file runs in the browser through Brython.
You can also run this file by itself (python3 hamming.py) to see the worked
round and a few checks printed in the terminal.
"""

import itertools
import json
import random

N = 7                    # length of a codeword
K = 4                    # length of a message
G = [1, 1, 0, 1]         # g(x) = 1 + x + x^3, lowest degree first


# ---------------------------------------------------------------------------
# Polynomials over F2, stored as lists of bits, lowest degree first
# ---------------------------------------------------------------------------

def trim(p):
    """Remove high-degree zero coefficients (keeps at least one entry)."""
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def degree(p):
    p = trim(p)
    if p == [0]:
        return -1
    return len(p) - 1


def poly_add(a, b):
    n = max(len(a), len(b))
    a = a + [0] * (n - len(a))
    b = b + [0] * (n - len(b))
    return trim([(x + y) % 2 for x, y in zip(a, b)])


def poly_mul(a, b):
    result = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    result[i + j] ^= 1
    return trim(result)


def poly_divmod(a, b):
    """Long division over F2. Returns (quotient, remainder)."""
    a = trim(a)
    b = trim(b)
    db = degree(b)
    if db < 0:
        raise ZeroDivisionError("division by the zero polynomial")
    rem = list(a)
    quot = [0] * max(1, len(a) - db)
    while degree(rem) >= db:
        shift = degree(rem) - db
        quot[shift] = 1
        for j, bj in enumerate(b):
            if bj:
                rem[j + shift] ^= 1
        rem = trim(rem)
    return trim(quot), rem


def pad(p, n):
    """Write a polynomial as exactly n bits."""
    p = trim(p)
    return p + [0] * (n - len(p)) if len(p) <= n else p


def poly_to_str(p):
    p = trim(p)
    if p == [0]:
        return "0"
    terms = []
    for i, c in enumerate(p):
        if c:
            terms.append("1" if i == 0 else ("x" if i == 1 else f"x^{i}"))
    return " + ".join(terms)


def bits_to_str(bits):
    return "".join(str(b) for b in bits)


def str_to_bits(s, n):
    s = s.strip().replace(" ", "")
    if len(s) != n or any(ch not in "01" for ch in s):
        raise ValueError(f"Please type exactly {n} digits, each a 0 or 1.")
    return [int(ch) for ch in s]


# ---------------------------------------------------------------------------
# The code
# ---------------------------------------------------------------------------

def g_divides_x7_minus_1():
    """x^7 - 1 = x^7 + 1 over F2. Returns (quotient, remainder)."""
    x7_plus_1 = [1, 0, 0, 0, 0, 0, 0, 1]
    return poly_divmod(x7_plus_1, G)


def encode(message):
    """c(x) = m(x) g(x), as 7 bits."""
    if len(message) != K:
        raise ValueError("a message has 4 bits")
    return pad(poly_mul(message, G), N)


def syndrome(word):
    """s(x) = r(x) mod g(x), as 3 bits."""
    _, rem = poly_divmod(word, G)
    return pad(rem, 3)


def is_codeword(word):
    return syndrome(word) == [0, 0, 0]


def unit_vector(i):
    e = [0] * N
    e[i] = 1
    return e


# x^i mod g for each position i: the "label" of point i.
POINT_LABELS = [syndrome(unit_vector(i)) for i in range(N)]
# Reverse lookup: syndrome -> position of the single flipped bit.
SYNDROME_TO_POSITION = {tuple(POINT_LABELS[i]): i for i in range(N)}


def message_from_codeword(codeword):
    """Undo the encoding: m(x) = c(x) / g(x)."""
    quot, rem = poly_divmod(codeword, G)
    assert degree(rem) < 0, "not a codeword"
    return pad(quot, K)


def flip(word, i):
    w = list(word)
    w[i] ^= 1
    return w


def cyclic_shift(word):
    """Multiply by x in F2[x]/(x^7 - 1): every bit moves up one, bit 6 wraps to 0."""
    return [word[-1]] + word[:-1]


def decode(received):
    """Correct at most one flipped bit. Returns a dictionary describing every step."""
    s = syndrome(received)
    ones = [i for i, b in enumerate(received) if b]
    label_sum = [0, 0, 0]
    for i in ones:
        label_sum = [(a + b) % 2 for a, b in zip(label_sum, POINT_LABELS[i])]
    assert label_sum == s   # adding labels is the same as reducing mod g
    if ones:
        added = " + ".join(f"v{i}" for i in ones)
        label_line = (f"Add the labels at the 1s: {added} = "
                      + " + ".join(bits_to_str(POINT_LABELS[i]) for i in ones)
                      + f" = {bits_to_str(s)}.")
    else:
        label_line = "There are no 1s, so the labels add up to 000."
    steps = [
        f"Received r = {bits_to_str(received)}, so r(x) = {poly_to_str(received)}.",
        label_line,
        f"This total, {bits_to_str(s)}, is called the syndrome. It equals r(x) mod g(x) = {poly_to_str(s)}.",
    ]
    if s == [0, 0, 0]:
        position = None
        corrected = list(received)
        steps.append("The syndrome is 000, so r is already a codeword and there is nothing to fix.")
    else:
        position = SYNDROME_TO_POSITION[tuple(s)]
        corrected = flip(received, position)
        steps.append(
            f"{bits_to_str(s)} is the label of dot {position}, so the decoder assumes bit {position} was flipped."
        )
        steps.append(f"Flip bit {position}. The corrected word is {bits_to_str(corrected)}.")
    message = message_from_codeword(corrected)
    steps.append(
        f"Divide by g(x): {poly_to_str(corrected)} = ({poly_to_str(message)})(1 + x + x^3), "
        f"so the message is {bits_to_str(message)}."
    )
    return {
        "received": received,
        "syndrome": s,
        "syndrome_str": poly_to_str(s),
        "error_position": position,
        "corrected": corrected,
        "message": message,
        "steps": steps,
    }


def all_codewords():
    return [encode(list(m)) for m in itertools.product([0, 1], repeat=K)]


def minimum_distance():
    words = all_codewords()
    return min(
        sum(a != b for a, b in zip(u, v))
        for u, v in itertools.combinations(words, 2)
    )


# ---------------------------------------------------------------------------
# The Fano plane
# ---------------------------------------------------------------------------

# Lines = supports of the weight-3 codewords. These are g, x g, ..., x^6 g,
# so the lines are {i, i+1, i+3} (mod 7) and multiplying by x rotates them.
FANO_LINES = sorted(
    sorted(i for i, b in enumerate(w) if b)
    for w in all_codewords() if sum(w) == 3
)

# Picture of the Fano plane: a triangle with its 3 vertices, 3 edge midpoints
# and center. Its 7 "lines" are the 3 sides, the 3 medians and the circle.
_SPOTS = {
    "A": (300, 40), "B": (60, 456), "C": (540, 456),          # vertices
    "D": (300, 456), "E": (420, 248), "F": (180, 248),        # midpoints of BC, CA, AB
    "O": (300, 317),                                           # center
}
_PICTURE_LINES = [
    ("A", "F", "B"), ("B", "D", "C"), ("C", "E", "A"),          # sides
    ("A", "O", "D"), ("B", "O", "E"), ("C", "O", "F"),          # medians
    ("D", "E", "F"),                                            # circle
]


# Which bit position sits at which spot. This matches the figure in the
# assignment (0 on top, 3 and 6 on the sides, 1 4 2 along the bottom, 5 in the
# middle). The check below confirms the drawn lines are exactly the code's lines.
_SPOT_OF = {"A": 0, "B": 1, "C": 2, "D": 4, "E": 6, "F": 3, "O": 5}


def _check_layout():
    code_lines = {frozenset(line) for line in FANO_LINES}
    drawn = {frozenset(_SPOT_OF[s] for s in line) for line in _PICTURE_LINES}
    assert drawn == code_lines, "picture lines do not match code lines"


_check_layout()
POINT_XY = [None] * N
for _name, _pos in _SPOT_OF.items():
    POINT_XY[_pos] = list(_SPOTS[_name])

DRAWN_LINES = []
for _line in _PICTURE_LINES:
    positions = [_SPOT_OF[s] for s in _line]
    DRAWN_LINES.append({"points": positions, "circle": _line == ("D", "E", "F")})


# ---------------------------------------------------------------------------
# Picture demo: send a black-and-white picture in blocks of 4 pixels
# ---------------------------------------------------------------------------

PICTURES = {
    "heart": [
        "00000000",
        "01100110",
        "11111111",
        "11111111",
        "11111111",
        "01111110",
        "00111100",
        "00011000",
    ],
    "sailboat": [
        "00010000",
        "00011000",
        "00011100",
        "00011110",
        "00011111",
        "00010000",
        "11111111",
        "01111110",
    ],
    "cat": [
        "10000001",
        "11000011",
        "11111111",
        "11011011",
        "11111111",
        "11100111",
        "01111110",
        "00111100",
    ],
}


def picture_bits(name="heart"):
    return [int(ch) for row in PICTURES[name] for ch in row]


def picture_encode(pixels):
    """Cut 64 pixels into 16 blocks of 4 and encode each block as a 7-bit codeword."""
    return [encode(pixels[start:start + K]) for start in range(0, len(pixels), K)]


def add_noise(words, p, seed=None):
    """Flip each bit of each word independently with probability p."""
    rng = random.Random(seed)
    return [[b ^ int(rng.random() < p) for b in w] for w in words]


def picture_decode(received, pixels):
    """
    Decode each received 7-bit word on its own (using only the received word),
    then compare with what was sent so the game can say what happened.
    """
    sent = picture_encode(pixels)
    decoded = []
    blocks = []
    for b, word in enumerate(received):
        result = decode(word)
        original_block = pixels[b * K:(b + 1) * K]
        flips = [i for i in range(N) if word[i] != sent[b][i]]
        if not flips:
            status = "clean"
        elif result["message"] == original_block:
            status = "fixed"
        else:
            status = "fooled"
        blocks.append({"flips": flips, "fix": result["error_position"], "status": status,
                       "syndrome": bits_to_str(result["syndrome"]),
                       "sent_pixels": bits_to_str(original_block),
                       "decoded_pixels": bits_to_str(result["message"]),
                       "sent_word": sent[b], "received": list(word),
                       "corrected": result["corrected"]})
        decoded.extend(result["message"])
    return {
        "decoded": decoded,
        "blocks": blocks,
        "wrong_pixels": sum(a != b for a, b in zip(pixels, decoded)),
        "flips": sum(len(bl["flips"]) for bl in blocks),
    }


def send_picture(p, seed=None, name="heart", pixels=None):
    """
    Send the picture through a channel that flips each bit with probability p.
    Uncoded: each pixel is sent as is (64 bits).
    Coded: each block of 4 pixels is encoded to 7 bits (112 bits), then decoded.
    The same random generator is used for both, so they face the same channel.
    """
    rng = random.Random(seed)
    if pixels is None:
        pixels = picture_bits(name)

    raw = [b ^ int(rng.random() < p) for b in pixels]

    decoded = []
    blocks_fixed = 0
    blocks_wrong = 0
    for start in range(0, len(pixels), K):
        block = pixels[start:start + K]
        sent = encode(block)
        received = [b ^ int(rng.random() < p) for b in sent]
        result = decode(received)
        if result["error_position"] is not None and result["message"] == block:
            blocks_fixed += 1
        if result["message"] != block:
            blocks_wrong += 1
        decoded.extend(result["message"])

    return {
        "original": pixels,
        "raw": raw,
        "decoded": decoded,
        "raw_errors": sum(a != b for a, b in zip(pixels, raw)),
        "decoded_errors": sum(a != b for a, b in zip(pixels, decoded)),
        "bits_sent_raw": len(pixels),
        "bits_sent_coded": len(pixels) // K * N,
        "blocks_fixed": blocks_fixed,
        "blocks_wrong": blocks_wrong,
    }


# ---------------------------------------------------------------------------
# The single entry point the webpage calls
# ---------------------------------------------------------------------------

def facts():
    quot, rem = g_divides_x7_minus_1()
    return {
        "g": poly_to_str(G),
        "x7_quotient": poly_to_str(quot),
        "x7_remainder": poly_to_str(rem),
        "codewords": [
            {"message": bits_to_str(m), "codeword": bits_to_str(encode(list(m))),
             "weight": sum(encode(list(m)))}
            for m in itertools.product([0, 1], repeat=K)
        ],
        "min_distance": minimum_distance(),
        "labels": [
            {"position": i, "residue": poly_to_str(POINT_LABELS[i]), "bits": bits_to_str(POINT_LABELS[i])}
            for i in range(N)
        ],
        "lines": FANO_LINES,
    }


def _plain(obj):
    """Turn tuples into lists everywhere, so any JSON library accepts the result
    (Brython's json module, unlike CPython's, refuses tuples)."""
    if isinstance(obj, (list, tuple)):
        return [_plain(x) for x in obj]
    if isinstance(obj, dict):
        return {k: _plain(v) for k, v in obj.items()}
    return obj


def api(command, args_json="{}"):
    args = json.loads(args_json)
    if command == "layout":
        out = {"xy": POINT_XY, "lines": DRAWN_LINES,
               "labels": [bits_to_str(l) for l in POINT_LABELS]}
    elif command == "encode":
        message = args["message"]
        codeword = encode(message)
        out = {"codeword": codeword, "poly": poly_to_str(codeword),
               "message_poly": poly_to_str(message)}
    elif command == "decode":
        out = decode(args["word"])
    elif command == "decode_text":
        try:
            out = decode(str_to_bits(args["text"], N))
        except ValueError as err:
            out = {"error": str(err)}
    elif command == "check":
        word = args["word"]
        out = {"is_codeword": is_codeword(word), "syndrome": syndrome(word),
               "syndrome_str": poly_to_str(syndrome(word))}
    elif command == "shift":
        word = cyclic_shift(args["word"])
        out = {"word": word, "is_codeword": is_codeword(word), "poly": poly_to_str(word)}
    elif command == "tally":
        # Running sum of the labels at the 1s, for the receiver's helper.
        word = args["word"]
        total = [0, 0, 0]
        rows = []
        for i, bit in enumerate(word):
            if bit:
                total = [(x + y) % 2 for x, y in zip(total, POINT_LABELS[i])]
                rows.append({"position": i, "label": bits_to_str(POINT_LABELS[i]),
                             "running": bits_to_str(total)})
        match = SYNDROME_TO_POSITION.get(tuple(total))
        out = {"rows": rows, "total": bits_to_str(total), "matches": match}
    elif command == "random_flip":
        out = {"position": random.randrange(N)}
    elif command == "picture":
        out = send_picture(float(args["p"]), args.get("seed"), args.get("name", "heart"), args.get("pixels"))
    elif command == "picture_average":
        p = float(args["p"])
        trials = int(args.get("trials", 200))
        runs = [send_picture(p, seed, args.get("name", "heart"), args.get("pixels")) for seed in range(trials)]
        out = {
            "trials": trials,
            "raw_avg": sum(r["raw_errors"] for r in runs) / trials,
            "decoded_avg": sum(r["decoded_errors"] for r in runs) / trials,
        }
    elif command == "pic_preset":
        out = {"pixels": picture_bits(args["name"])}
    elif command == "pic_encode":
        out = {"words": picture_encode(args["pixels"])}
    elif command == "pic_noise":
        out = {"words": add_noise(args["words"], float(args["p"]))}
    elif command == "pic_decode":
        out = picture_decode(args["received"], args["pixels"])
    elif command == "facts":
        out = facts()
    else:
        out = {"error": f"unknown command {command}"}
    return json.dumps(_plain(out))


# ---------------------------------------------------------------------------
# Run in a terminal: worked round and checks
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    quot, rem = g_divides_x7_minus_1()
    print(f"x^7 + 1 = ({poly_to_str(G)}) * ({poly_to_str(quot)}) + {poly_to_str(rem)}")
    print(f"Number of codewords: {len(all_codewords())}, minimum distance: {minimum_distance()}")
    print("Lines of the Fano plane:", FANO_LINES)
    print()

    print("Worked round: message 1010, flip bit 4")
    m = [1, 0, 1, 0]
    c = encode(m)
    print(f"  m(x) = {poly_to_str(m)}")
    print(f"  c(x) = m(x) g(x) = {poly_to_str(c)}  ->  {bits_to_str(c)}")
    r = flip(c, 4)
    print(f"  received {bits_to_str(r)}")
    for line in decode(r)["steps"]:
        print("  " + line)
    print()

    print("Two flips: message 1010, flip bits 0 and 1")
    r2 = flip(flip(c, 0), 1)
    for line in decode(r2)["steps"]:
        print("  " + line)
    print()

    print("Cyclic shift of 1110010:", bits_to_str(cyclic_shift(c)),
          "codeword?", is_codeword(cyclic_shift(c)))
