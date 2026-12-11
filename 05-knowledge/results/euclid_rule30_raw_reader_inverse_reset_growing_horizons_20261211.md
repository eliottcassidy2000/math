# Raw Rule 30 readers: a uniform asymptotic when both dimensions grow

This makes [Hadamard's inverse-register argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797027693529869) quantitative. Let C_{m,P}(b) be the number of **raw** width-m words obtainable after P moving-frame updates with a specified right background b of 2P bits. For m>=2P,
```
0 <= C_{m,P}(b)/2^(m-2P) - 1
  <= 4^P * Pr(T_1 + ... + T_P > m-2P),
```
where the T_i are independent with exact probability generating function
```
E[z^T] = z^4/((2-z)*(4-2z-z^3)),      E[T]=10.
```
The basic bound gives relative error at most 0.934^P when m>=29P. Counting only the unresolved inverse layers improves this to **3P*0.952^P when m>=16P** (below), uniformly in b. An exponentially decaying bound in m at any fixed P follows from the same inequality. This concerns raw words, not discrepancies with the initial reader bit.

**Exact reset law.** In a single inverse step, a register (a,b) reads y and moves to (b,y XOR (a OR b)). Number the four states by 2a+b; a set of possible states is encoded as a bitmask. Under independent fair y the transient masks have the following successors, with 0-input first:
```
3: 9,6    5: 3,3    6: 10,5    7: 11,7
9: 9,6   10: 8,4   11: 9,6   15: 11,7
```
The singleton masks 4,8 are absorbing for the hitting-time question. Let A be the hitting-time generating function from masks 3,9,11; B from 6. Then A=z(A+B)/2 and B=z^2(1+A)/2. The function from 15 equals that from 7 and is zA/(2-z), giving the stated expression.

**Coupled inverse layers.** Specify any 2P left seed bits and solve the triangular inverse as P layers. The first layer reads y_i and emits a bit at i+2; the second emits at i+4, and so on. Earlier emitted bits and free left seeds are supplied before the next input in each register. At each position i the stream entering any layer, from any fixed reference lift, is y_i XOR a function of y_0,...,y_(i-1) and the fixed left seed bits. Thus at each layer the common stream, once all upstream registers have coalesced, is fresh fair even after the previous layer's stopping time. For a conservative bound, restart the *set* at all four possible states when beginning each new layer. The P successive conservative reset times then have the independent law above.

For a uniform random y of length m, if all layers have reset by the time the first m-2P bits are read, all lifts prescribe the same final 2P input bits. (The final layer emits at i+2P; read two further bits per inverse layer.) Any fixed lift has a uniform right boundary when m>=2P: those bits are the last 2P y bits transformed by a causal bijection. Therefore the probability that *some* lift prescribes b lies between 2^(-2P) and 2^(-2P)+Pr(sum T_i>m-2P). Multiplying by the number of y words proves the inequality. Finally set z=9/8; its generating function equals 6561/1169, so Markov's inequality at m>=29P gives
```
(4 * (6561/1169) / (9/8)^27)^P < 0.934^P.
```
The constant 29 is a sufficient aspect ratio, not an optimal threshold.

## Partial synchronization improves the aspect ratio to 16

Write k=m-2P, S_n=T_1+...+T_n, and J=max{0<=n<=P:S_n<=k}. At position k at least the first J inverse register states are common to all lifts. For given prefix y_0,...,y_(k-1), there are therefore at most 4^(P-J) different complete register state vectors that can generate the remaining suffix. From any one such vector the last 2P output bits y map causally and bijectively onto the final right boundary of the reconstructed word. Conditionally, the probability of some lift prescribing b is thus at most 4^(P-J)*2^(-2P); the event is a union over possible register state vectors after the prefix, not over arbitrary future solutions.

Divide by 2^(-2P) and average over prefixes. The relative excess is at most
```
E[4^(P-J)]-1
 = 3 sum_{n=1}^P 4^(P-n) Pr(S_n > k)
 <= 3 z^(-k) sum_{n=1}^P 4^(P-n) (E[z^T])^n.
```
At z=277/250=1.108 the generating function is below 4, and 4/z^14<0.952. When m>=16P this gives at most 3P*0.952^P. The exact positive solution of E[z^T]=4 improves the sufficient asymptotic coefficient to just above 15.5; no optimal threshold is claimed.
