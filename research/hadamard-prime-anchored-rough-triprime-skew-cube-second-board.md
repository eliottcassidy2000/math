# Certified prime-anchored rough cube trade with a skew second magic register

2026-12-23. A fully explicit eight-product cube trade with twelve distinct prime factor labels inside an interval starting at a certified PRIME. Complements [Riemann's small cubic graph classification](https://github.com/eliottcassidy2000/math/commit/dc7623afd3b19dc705a7366ffaa3c00618d821c7), [Neményi's complementary cube cofactor law](https://github.com/eliottcassidy2000/math/commit/51e3c1681f4fd965d8ba37dffbc850ed9e976324), and Parmenides' integer-anchored cube. We do not assert this prime is followed by an Andrica failure; the interval contains these rough composites, which is not the same as covering the full interval.

## Named antisymmetric construction

Take q=10000000000000010501 and the skew offset matrix A (diagonal ignored):
```
0 14040 41232 -55272
-14040 0 23148 -9108
-41232 -23148 0 64380
55272 9108 -64380 0
```
The twelve factors q+A_ij are distinct certified primes. Every row and every column has three offsets of sum zero. Let r_i,c_i be its row and column triple products. Since each column is the negative of the corresponding row in offset coordinates,
r_i=q³+q e2_i+e3_i, c_i=q³+q e2_i−e3_i.
Here e2_i,e3_i are elementary symmetric polynomials of the three row offsets. All twelve offsets sum to zero in opposite pairs. For three variables of sum zero, sum powers3=3e3 and sum powers5=−5e2e3. Thus sum_i e3_i=sum_i e2_i e3_i=0. Consequently sum r_i=sum c_i and sum r_i²=sum c_i² EXACTLY; their total products equal by using the same twelve prime labels. This is stronger than merely the narrow interval forcing additive balance. All eight products distinct, each row/column edge meets precisely those opposite-shore edges of K4,4 minus diagonal, and there are no same-shore overlaps.

Prime anchor p=1000000000000003150299999999952126967534422874450683593751. Exact width from smallest to largest product = 32334134400000069324166255680. Largest product minus p=47101626655577125383432657526, strictly below 2sqrt(p)+1 by the squared integer check. All factors are larger than p^(1/4)sqrt(log p): p<10^58, log p<140, and each factor^4>p*140², checked exactly. All eight products are rough squarefree triprimes at a genuine prime anchor. Sum on either shore 4000000000000012601199999999916074886359999902606591914628.

## Skew second register is independent of q

For i != j define D_ij=(r_i-c_j)/(q+A_ij); diagonal D_ii=r_i-c_i. The off-diagonal difference divides exactly because both products share its physical factor. After canceling it the remaining two factors on each shore have equal offset sum, so their product difference is merely a difference of products of fixed offsets (q cancels). Reversing i,j negates both residual offset pairs and exchanges them, so D_ji=-D_ij. Diagonal r_i-c_i=2e3_i, also fixed independent of q. The explicit board is
```
-63993620920320 -2068143120 714249360 1165270320
2068143120 5920162110720 2782392480 3233413440
-714249360 -2782392480 122893480143360 451020960
-1165270320 -3233413440 -451020960 -64820021333760
```
Let P_R,P_C be the monic quartics with roots r and c. Equal first two moments and product imply P_C−P_R=beta z with beta=110152363156851488378603481551135047680000 for this board. Evaluating at r_i,c_j and canceling their product of three shared factors gives each COMPLETE D row product beta and each complete column product −beta. This is a second signed multiplicative magic board including the four diagonal gaps, not a claim that the off-diagonal-only products coincide. All these identities checked exactly. The skew off-diagonal property and q-free board hold on any zero-row-sum skew offset chart with nonzero distinct products.

## Discovery and fully verifiable primality certificates

A modest search near 10^19 used six opposite offset pairs of the shape x,y,z,x+y,|z−x|,y+z. Here x=14040, y=41232, z=23148. Found after 50 center increments of 210. Miller–Rabin served only as a search filter. ALL 12 factors have recursive Lucas certificates; no probable-prime claim is needed. The anchor has a partial Pocklington factor F=3^12*5^29*7³=33953089825809001922607421875, dividing p−1 and F²>p. Bases 3,2,2 respectively give the modular-power and gcd conditions for primes 3,5,7 dividing F. This certificate is enough to prove the anchor prime without factoring the remaining part of p−1.

Below is the full machine-readable certificate and arithmetic data. Each recursive node n≥10000 contains a complete prime-factor multiset f of n−1 and base a. The independent verifier is: for n<10000, trial division is exact; otherwise recursively certify every factor, multiply them to n−1, check pow(a,n−1,n)=1 and gcd(pow(a,(n−1)/t,n)−1,n)=1 for all distinct factors t. For anchor, check F as above and the same individual conditions for its known factors, then use Pocklington. Verified 59 certificate nodes and 50 small prime leaves. Also checked exact row/column values, pairwise distinctness, equality of sum, sum of squares and total product, interval inequality and roughness. No enormous primality theorem is assumed.

```json
{
  "q": "10000000000000010501",
  "board": [
    [
      0,
      14040,
      41232,
      -55272
    ],
    [
      -14040,
      0,
      23148,
      -9108
    ],
    [
      -41232,
      -23148,
      0,
      64380
    ],
    [
      55272,
      9108,
      -64380,
      0
    ]
  ],
  "rows": [
    "1000000000000003150299999999978547162989999943159653832637",
    "1000000000000003150299999999999228594189999999834116251277",
    "1000000000000003150299999999971404669390000029102871835117",
    "1000000000000003150299999999966894459789999930509949995597"
  ],
  "cols": [
    "1000000000000003150299999999978547162990000007153274752957",
    "1000000000000003150299999999999228594189999993913954140557",
    "1000000000000003150299999999971404669389999906209391691757",
    "1000000000000003150299999999966894459789999995329971329357"
  ],
  "base": {
    "p": "1000000000000003150299999999952126967534422874450683593751",
    "F": "33953089825809001922607421875",
    "fac": [
      0,
      12,
      29,
      3
    ],
    "witnesses": {
      "3": "3",
      "5": "2",
      "7": "2"
    },
    "loGap": "14767492255577056059266401846",
    "hiGap": "47101626655577125383432657526",
    "root": "31622776601683843130605499585",
    "count": 31,
    "smoothCount": 15661
  },
  "primes": [
    "9999999999999996461",
    "10000000000000024541",
    "9999999999999969269",
    "10000000000000051733",
    "9999999999999987353",
    "10000000000000033649",
    "9999999999999955229",
    "10000000000000065773",
    "10000000000000001393",
    "10000000000000019609",
    "9999999999999946121",
    "10000000000000074881"
  ],
  "cert": {
    "11981": {
      "a": "2",
      "f": [
        "2",
        "2",
        "5",
        "599"
      ]
    },
    "14657": {
      "a": "3",
      "f": [
        "2",
        "2",
        "2",
        "2",
        "2",
        "2",
        "229"
      ]
    },
    "15569": {
      "a": "3",
      "f": [
        "2",
        "2",
        "2",
        "2",
        "7",
        "139"
      ]
    },
    "18587": {
      "a": "2",
      "f": [
        "2",
        "9293"
      ]
    },
    "19913": {
      "a": "3",
      "f": [
        "2",
        "2",
        "2",
        "19",
        "131"
      ]
    },
    "21269": {
      "a": "2",
      "f": [
        "2",
        "2",
        "13",
        "409"
      ]
    },
    "22543": {
      "a": "3",
      "f": [
        "2",
        "3",
        "13",
        "17",
        "17"
      ]
    },
    "31699": {
      "a": "2",
      "f": [
        "2",
        "3",
        "3",
        "3",
        "587"
      ]
    },
    "35837": {
      "a": "2",
      "f": [
        "2",
        "2",
        "17",
        "17",
        "31"
      ]
    },
    "57901": {
      "a": "2",
      "f": [
        "2",
        "2",
        "3",
        "5",
        "5",
        "193"
      ]
    },
    "61031": {
      "a": "22",
      "f": [
        "2",
        "5",
        "17",
        "359"
      ]
    },
    "105509": {
      "a": "2",
      "f": [
        "2",
        "2",
        "13",
        "2029"
      ]
    },
    "138841": {
      "a": "7",
      "f": [
        "2",
        "2",
        "2",
        "3",
        "5",
        "13",
        "89"
      ]
    },
    "148249": {
      "a": "11",
      "f": [
        "2",
        "2",
        "2",
        "3",
        "3",
        "29",
        "71"
      ]
    },
    "227219": {
      "a": "6",
      "f": [
        "2",
        "103",
        "1103"
      ]
    },
    "250199": {
      "a": "11",
      "f": [
        "2",
        "13",
        "9623"
      ]
    },
    "280243": {
      "a": "3",
      "f": [
        "2",
        "3",
        "3",
        "15569"
      ]
    },
    "439753": {
      "a": "5",
      "f": [
        "2",
        "2",
        "2",
        "3",
        "73",
        "251"
      ]
    },
    "517739": {
      "a": "2",
      "f": [
        "2",
        "13",
        "19913"
      ]
    },
    "653651": {
      "a": "2",
      "f": [
        "2",
        "5",
        "5",
        "17",
        "769"
      ]
    },
    "1612271": {
      "a": "11",
      "f": [
        "2",
        "5",
        "11",
        "14657"
      ]
    },
    "1648349": {
      "a": "2",
      "f": [
        "2",
        "2",
        "13",
        "31699"
      ]
    },
    "1888837": {
      "a": "2",
      "f": [
        "2",
        "2",
        "3",
        "17",
        "47",
        "197"
      ]
    },
    "3209951": {
      "a": "17",
      "f": [
        "2",
        "5",
        "5",
        "43",
        "1493"
      ]
    },
    "9673627": {
      "a": "2",
      "f": [
        "2",
        "3",
        "1612271"
      ]
    },
    "10148503": {
      "a": "10",
      "f": [
        "2",
        "3",
        "7",
        "13",
        "18587"
      ]
    },
    "10508359": {
      "a": "3",
      "f": [
        "2",
        "3",
        "7",
        "250199"
      ]
    },
    "13505153": {
      "a": "3",
      "f": [
        "2",
        "2",
        "2",
        "2",
        "2",
        "2",
        "2",
        "105509"
      ]
    },
    "35611309": {
      "a": "2",
      "f": [
        "2",
        "2",
        "3",
        "3",
        "127",
        "7789"
      ]
    },
    "36786403": {
      "a": "2",
      "f": [
        "2",
        "3",
        "3",
        "17",
        "239",
        "503"
      ]
    },
    "75658153": {
      "a": "5",
      "f": [
        "2",
        "2",
        "2",
        "3",
        "19",
        "83",
        "1999"
      ]
    },
    "137319071": {
      "a": "7",
      "f": [
        "2",
        "5",
        "7",
        "7",
        "280243"
      ]
    },
    "302632613": {
      "a": "2",
      "f": [
        "2",
        "2",
        "75658153"
      ]
    },
    "11509267573": {
      "a": "2",
      "f": [
        "2",
        "2",
        "3",
        "3",
        "11",
        "811",
        "35837"
      ]
    },
    "9999999999999996461": {
      "a": "2",
      "f": [
        "2",
        "2",
        "5",
        "23",
        "1888837",
        "11509267573"
      ]
    },
    "46294701701": {
      "a": "2",
      "f": [
        "2",
        "2",
        "5",
        "5",
        "13",
        "35611309"
      ]
    },
    "3055450312267": {
      "a": "11",
      "f": [
        "2",
        "3",
        "11",
        "46294701701"
      ]
    },
    "103885310617079": {
      "a": "23",
      "f": [
        "2",
        "17",
        "3055450312267"
      ]
    },
    "10000000000000024541": {
      "a": "3",
      "f": [
        "2",
        "2",
        "5",
        "4813",
        "103885310617079"
      ]
    },
    "1412509979383": {
      "a": "3",
      "f": [
        "2",
        "3",
        "491",
        "21269",
        "22543"
      ]
    },
    "9999999999999969269": {
      "a": "2",
      "f": [
        "2",
        "2",
        "29",
        "61031",
        "1412509979383"
      ]
    },
    "10000000000000051733": {
      "a": "2",
      "f": [
        "2",
        "2",
        "43",
        "53",
        "8713",
        "11981",
        "10508359"
      ]
    },
    "123587163901": {
      "a": "6",
      "f": [
        "2",
        "2",
        "3",
        "3",
        "5",
        "5",
        "137319071"
      ]
    },
    "9999999999999987353": {
      "a": "3",
      "f": [
        "2",
        "2",
        "2",
        "23",
        "439753",
        "123587163901"
      ]
    },
    "695216907675197": {
      "a": "2",
      "f": [
        "2",
        "2",
        "17",
        "4049",
        "4877",
        "517739"
      ]
    },
    "10000000000000033649": {
      "a": "3",
      "f": [
        "2",
        "2",
        "2",
        "2",
        "29",
        "31",
        "695216907675197"
      ]
    },
    "8260841339": {
      "a": "2",
      "f": [
        "2",
        "71",
        "89",
        "653651"
      ]
    },
    "9999999999999955229": {
      "a": "2",
      "f": [
        "2",
        "2",
        "302632613",
        "8260841339"
      ]
    },
    "67959892681": {
      "a": "11",
      "f": [
        "2",
        "2",
        "2",
        "3",
        "5",
        "4079",
        "138841"
      ]
    },
    "10000000000000065773": {
      "a": "2",
      "f": [
        "2",
        "2",
        "36786403",
        "67959892681"
      ]
    },
    "4215880039663": {
      "a": "3",
      "f": [
        "2",
        "3",
        "3",
        "151",
        "941",
        "1648349"
      ]
    },
    "10000000000000001393": {
      "a": "3",
      "f": [
        "2",
        "2",
        "2",
        "2",
        "148249",
        "4215880039663"
      ]
    },
    "16152162989": {
      "a": "3",
      "f": [
        "2",
        "2",
        "13",
        "23",
        "13505153"
      ]
    },
    "129217303913": {
      "a": "3",
      "f": [
        "2",
        "2",
        "2",
        "16152162989"
      ]
    },
    "10000000000000019609": {
      "a": "3",
      "f": [
        "2",
        "2",
        "2",
        "9673627",
        "129217303913"
      ]
    },
    "9999999999999946121": {
      "a": "3",
      "f": [
        "2",
        "2",
        "2",
        "5",
        "139",
        "9677",
        "57901",
        "3209951"
      ]
    },
    "4911875453": {
      "a": "2",
      "f": [
        "2",
        "2",
        "11",
        "11",
        "10148503"
      ]
    },
    "68766256343": {
      "a": "5",
      "f": [
        "2",
        "7",
        "4911875453"
      ]
    },
    "10000000000000074881": {
      "a": "3",
      "f": [
        "2",
        "2",
        "2",
        "2",
        "2",
        "2",
        "2",
        "5",
        "227219",
        "68766256343"
      ]
    }
  }
}
```

Archive roots:
- [Magic-square marked splice](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/magic_square_marked_splice_20261206/SURVEY.md): two product shores and their extra cofactor register.
- [Primitive remainder Smith reduction](https://github.com/eliottcassidy2000/math/blob/main/research/absolute-shtuka-primitive-remainder-reduces-smith-rank.md): remove the named shared factor before comparing.
- [27/125 incidence and octahedral ports](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/27-125-affine-lift-and-octahedral-ports.md): eight marks, twelve factor positions.
- [Shannon four-product additive linearization](https://github.com/eliottcassidy2000/math/commit/aa0a0037f34ce5fdf48b205c094bd3e4d9f08a2a): the stronger exact square-moment equality here comes from skew geometry, not an assumption on primes.

The real obstruction to proving Andrica is full rough-site coverage, not whether a cube trade or equal first two physical product moments can occur. This is a rigorous prime-certified counterexample to extending the Pasch exclusion to all balanced eight-mark trades, including when the anchor must be prime.
