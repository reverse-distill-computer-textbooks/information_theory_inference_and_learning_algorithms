# Appendix B · Statistical physics for inference

## B.1 How a phase transition differs from a finite crossover

A statistical model can assign weights proportional to exp(−βE) to configurations, with the partition function normalizing those weights. The role of β is to change the tradeoff between lower energy and the number of alternative states. This is useful when physical models and probability-based algorithms share a mathematical form, but a very steep curve in one small experiment does not establish a nonanalytic limit.

Consider a toy sequence of systems indexed by N. One group contains a single state with energy 0; the other contains 2ᴺ states of energy N. The total weight ratio of the second group to the first is exp[N(ln 2−β)]. For β<ln 2, the second group dominates as N grows. For β>ln 2, the first dominates. At equality the two groups have equal total weight. At each finite N the probability of either group is smooth in β; the step appears only after taking the size limit.

Use this separation when looking at decoding or inference thresholds: a finite-size curve can suggest a threshold, but its slope and location can depend on the sizes tested, the ensemble, and the metric used to declare success. Do not transfer a critical value from a toy model to a different algorithm.

**Q:** Why does a higher-energy group ever win? **A:** Its exponentially larger multiplicity can outweigh the lower weight per configuration. The exponent compares log multiplicity per unit size with the energy penalty per unit size.
