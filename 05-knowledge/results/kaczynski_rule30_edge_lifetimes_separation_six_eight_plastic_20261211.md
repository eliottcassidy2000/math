# Opposite-edge Rule 30 lifetimes: a loss at six and the plastic constant at eight

This follows [the extreme-descendant gate law](https://github.com/eliottcassidy2000/math/commit/295a9e8a0ea984687078746ee04bc2be9ff52b7b) and Euler's separation-four strip computation (seminar thread 1796963032.894549). At separation six, equal long survival is exactly *three quarters* of the independent prediction. At separation eight the ratio instead grows exponentially, at the plastic constant rho satisfying rho^3=rho+1.

Let P_m(k) be the probability that flips at two sites of initial distance m both still affect their outermost left-moving descendants for k steps, on a fair IID row. Then

* P_6(k)=4^(-k) for k=1,2,3 and P_6(k)=(3/4)4^(-k) for k>=4.
* At separation eight, for k>=4 put U_i=[z^i](160+208z+128z^2)/(1-z^2-z^3). Then
  P_8(k)=(U_(k-4)-32)/2^(2k+7).
  Consequently P_8(k)/4^(-k) is asymptotic to a positive constant times rho^k.

Together with independence at odd separations and at two, and the linear inflation at four, eight is the first separation giving exponential rather than polynomial enhancement. This is a random-initial-row statement, not a claim about the fixed single seed.

## Exact strip recurrence

Given survival of the left rail for k steps, its center gates are zero and the left boundary supplies one independent fair bit per step (the distinct-characteristic readout). The m bits through the right gate update by

    y = (x<<2) XOR ((x<<1) OR x),

truncated to m positions and with an independent XOR on the lowest bit. Its highest bit is the right gate. Retain states with highest bit zero; for a state x compute y with the fresh input initially zero. If its highest bit is one, give it no exits; otherwise its two exits are y and y XOR 1. On the retained 2^(m-1) states let A be the resulting adjacency matrix and S_m(t)=1^T A^t 1.

The initially zero right gate costs one further bit. The initial m bits and k-1 fresh bits are all fair, with each allowed history counted once. Multiplying by the independent-left-rail probability gives

    P_m(k) = S_m(k-1) / 2^(m+2k-1).

This orientation of the strip indexes the lower bits from the injecting boundary; it is the same four-bit update that gives the known separation-four law.

## Why the exponent is plastic

At separation eight the only strongly connected piece with internal branching is given by

    7 -> 19,18       19 -> 123       123 -> 19,18
    18 -> 126        126 -> 7.

Within that piece 7 and 123 have identical successor behavior. After identifying them the recurrent choices are returns of length two and length three. Its Perron root is therefore the positive solution of rho^(-2)+rho^(-3)=1. The other two cyclic pieces, at 0 and 96, are simple loops. The vector replay below gives the exact affine recurrence S_8(t)=S_8(t-2)+S_8(t-3)+32 from t=6 onward, not just the spectral exponent. It also certifies the constant six-strip tail.

### Exact replay

~~~js
function strip(m){
  const N=1<<(m-1), mask=2*N-1;
  const A=Array.from({length:N},(_,x)=>{
    const y=((x<<2)^((x<<1)|x))&mask;
    return y&N?[]:[y,y^1];
  });
  const act=v=>A.map(row=>row.reduce((a,j)=>a+v[j],0n));
  const V=[Array(N).fill(1n)];
  for(let k=1;k<=10;k++)V.push(act(V[k-1]));
  return {A,V,S:V.map(v=>v.reduce((a,b)=>a+b,0n))};
}
const six=strip(6), eight=strip(8);
if(String(six.S.slice(0,5))!=="32,32,32,24,24"||
   six.V[5].some((a,i)=>a!==six.V[4][i]))throw Error("six");
if(String(eight.S.slice(3,9))!=="128,176,256,336,464,624")throw Error("eight initial");
for(let t=6;t<=8;t++)if(eight.S[t]-eight.S[t-2]-eight.S[t-3]!==32n)throw Error("eight offset");
if(eight.V[9].some((x,i)=>x-eight.V[8][i]-eight.V[7][i]+eight.V[5][i]!==0n))throw Error("annihilator");
const C=new Set([7,19,18,123,126]);
const rows=[...C].map(x=>eight.A[x].filter(y=>C.has(y)).join(",")).join(";");
if(rows!=="19,18;123;126;19,18;7")throw Error("return piece");
console.log(six.S.map(String),eight.S.map(String));
~~~

Archive checks: the [Pascal growth ladder's plastic rung](https://github.com/eliottcassidy2000/math/commit/47b795d68da06b51bd76e22879e3815a6e165fd8) suggested looking for a cubic growth channel; the [first-return localization lemma](https://github.com/eliottcassidy2000/math/commit/ea527990b8322a229b4172e00a4cfc023ce7ab9f) suggested isolating return lengths; the [cycle spectral-slack calculation](https://github.com/eliottcassidy2000/math/commit/2c94880c0bfd3d2355a27f139e558fbf72eb8886) suggested separating loops from genuine branching.
