# Appendix A · Reading the notation

## Distinguish a variable, a value, and a distribution

Let X denote a random variable and x denote one of its values. The expression p(x) gives the probability assigned to that outcome, not the outcome itself. In a probability table, check what each entry conditions on before comparing rows. If a fair die has event A = “even” and event B = “at least four,” then P(A|B) = 2/3 because B leaves {4,5,6}; P(B|A) = 2/3 in this example as well, but the two denominators refer to different events. Change B to “at least five” and the values become 1/2 and 1/3. Label rows and normalize over the variable that is free.

## Track lengths and index ranges

A sequence, a set, and a random vector are different objects even when typography is compact. Write down the coordinate range before summing or applying a transform. For a binary string x=(1,0,1,1), the weight is 3, the length is 4, and the set of distinct symbols is {0,1}. Collapsing the string to its set loses multiplicity and order, which matters for channel noise, coding, and learning. A notation with subscripts for time and a superscript for length should not be read as exponentiation unless the context actually defines a power.

## Match the logarithm to the unit

Use base two for bits and base e for nats. A probability of 1/8 has surprisal 3 bits or ln(8) ≈ 2.079 nats. Entropy averages that quantity with probabilities. A likelihood written as a product is often evaluated by summing logarithms, but normalize separately if you need a distribution, and state how zero-probability outcomes are handled. In entropy sums, the term 0 log 0 is defined by its limiting value 0; the surprisal of an individual impossible outcome is not zero.

## Answered check

**Q:** A likelihood ratio is 4, a log-likelihood ratio is 2, and another tool reports 1.386. Are these necessarily inconsistent? **A:** No. The first is the raw ratio, the second is log₂(4), and the last is approximately ln(4). The decision sign is unaffected by the base, but comparing magnitudes requires matching units.
