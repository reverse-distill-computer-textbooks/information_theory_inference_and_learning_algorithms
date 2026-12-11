# Information Theory, Inference, and Learning Algorithms: Study companion

Original study notes for David J. C. MacKay’s *Information Theory, Inference, and Learning Algorithms* (Cambridge University Press, 2003 first printing). The 50 chapters and three appendices follow the first printing’s order and 302 numbered sections. Modernized subtitles, illustrations, and solved exercises are original; chapters with no printed section numbers have clearly editorial headings.

- [Start here](start.md) or [browse individual Markdown chapters](chapters/).
- Run the searchable reader locally: `python3 -m http.server 8000 --bind 127.0.0.1`. Open `http://127.0.0.1:8000/`. The reader loads pinned CDN assets; the separate notes and examples work without them.
- Main themes: compression and error correction, exact and approximate probabilistic inference, neural learning, and sparse-graph codes.

## Run and test the examples

Python 3.10+ and Rust with edition 2021 support. No language dependencies.

```sh
python3 -m unittest discover -s tests -v
for name in marginals fountain; do
  python3 "examples/$name.py"
  rustc --edition=2021 "examples/$name.rs" -o "/tmp/mackay-$name"
  "/tmp/mackay-$name"
  rustc --edition=2021 --test "examples/$name.rs" -o "/tmp/mackay-$name-test"
  "/tmp/mackay-$name-test"
done
```

The exact-marginal lab checks 381 short observation/model combinations against path enumeration and a 4,000-observation numeric stress case. The XOR repair lab checks 1,024 systems against enumeration and tests rank-deficiency, recovery, duplicates, and contradiction.

## Edition and license

- [Author’s edition and revision record](https://www.inference.org.uk/mackay/itila/book.html).
- [First-printing v6.0 at the University of New Mexico](https://cs.unm.edu/~williams/cs530/book.l.pdf), compared against [the author’s later fourth-printing PDF](https://www.inference.org.uk/itprnn/book.pdf) for numbering. Chapter 8 keeps its first-printing wording.
- The MIT license covers the original companion, not the source textbook. No textbook or exercise text is bundled.
