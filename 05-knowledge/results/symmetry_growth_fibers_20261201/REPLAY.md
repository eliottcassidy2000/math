# Reproduction receipt

All five Python programs completed under stock Python 3 with assertions enabled. The C++ program completed for each of its three primes. These are integer or rational computations. The probability limits and the infinitely many depths use the mathematical proofs.

Run from this result directory. The C++ binary goes into a new temporary directory.

```sh
python3 -B arithmetic_replay.py
python3 -B geometry_replay.py
python3 -B lrc_replay.py --deep
python3 -B sign_replay.py
python3 -B tournament_replay.py
replay_dir=$(mktemp -d)
c++ -std=c++17 -O3 -Wall -Wextra -Werror overlap_replay.cpp -o "$replay_dir/overlap"
"$replay_dir/overlap" 3
"$replay_dir/overlap" 5
"$replay_dir/overlap" 7
```

| Run | SHA-256 of source | SHA-256 of stdout |
|---|---|---|
| arithmetic | 691c773ae8d3e6ee8348cbbc9c9ff304d5d565eb353995569d05a8573016e9d6 | 86d3f43d46036ae386a2ad4b7006cceb71c82afd9c03e2029edd652f1ee612ca |
| geometry | 2b72886205ec6869803120891898a21aae313e2118abda97298ce022f337e844 | fc9f0b0fac43d57dfe99fe2c175d030b80763d831e30dbf3b1205ad692c97953 |
| lrc | 347ee45134eda5f80bd01d912e6907a351a1fa803136d2a86f20f70a951f9e07 | 3ed3815c108b9096828b238bfb2118c72abdade310558e1013c94e16eb252751 |
| sign | 0830505d7bd3d33d102aeb4b3ed1ea9da2cad9413846d2ca3fe736019b105d59 | 09cd397ffb8d6310413380e7870682196d3aefc5ba5e5442722b922a3b7740ba |
| tournament | 0fe61de93e52b64ead929bd7e14568cca983ab254197ceccc06d27eb0fc7b4ae | b32126a5a26cb1077fbbba0af8e6d31063acbf2741d080c80d681a4d195662c4 |
| overlap3 | bab15fcc5230538b322d2411785c2fecb7d5dd2dfd794340b21e0ae30ee0efc2 | ada81ef05cd098aafe1cb553d67e1a44bfb4f055127b3fbec1cd07909754dd96 |
| overlap5 | bab15fcc5230538b322d2411785c2fecb7d5dd2dfd794340b21e0ae30ee0efc2 | e3b7d1f5ad66fe1dc8a93044170ee93c5301c6a42db21f256804f2b7e5c1439c |
| overlap7 | bab15fcc5230538b322d2411785c2fecb7d5dd2dfd794340b21e0ae30ee0efc2 | cc4c326f0d621e87fb184d1866dae8ece428df14661483d175084b78dc3b9040 |

The order-eight input bank has SHA-256 `86df994d7c4f535d1ea7fc7f452c07177a426f5fe12efa37e2134dbe0f192f5b`. The sign replay also imports the arithmetic and tournament replay programs listed above. The combined text records each stdout verbatim under its run name and has SHA-256 `ef0e315414fa0a2f27fee9fb6bd5ab81c71cbf29115a5a12e0cdecd6e31172eb`. [Actual output](replay-output.txt) · [Tournament bank](../../../session212/cycle-spectrum/tournaments8.txt)
