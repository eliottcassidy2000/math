# Four pairs reach 105; eight arbitrary row-one flips still fail at 117

The proposed 72,87,102,117 depth ladder fails at 117 even after removing the pairing restriction. Under the same positivity, fully marked start and unscaled drivers, there is **no admissible depth-117 tape with at most eight row-one flips**. The five-prime wheel and relative mod-17 mask leave 27 marked histories; prime 19 vetoes every one. This extends [the four-pair exclusion](./gilbreath-four-paired-flips-depth-117-rung-excluded.md), which left 23 histories after mod 17.

The four-pair search from depth 103 through 120 gives admissible templates at 104 and 105 only. In particular there are two distinct surviving words at depth 105:
```text
01110110101100101101100101010100001001101010111010111111010101010100100100110101000000101101111000010011  91,90,63,62,57,56,12,11
11001011101100111111110010010011010100010111111011001000000100110111101101111011010101111011111101010011  101,100,89,88,86,85,19,18
```
Counts here are marked wheel phases. At every excluded depth in this bracket every survivor is vetoed by one of 19,23,29,31. No claim is made outside the bracket or about actual prime realizations.

## An exact launch extension and why it cannot recur forever

A leading zero top sign with no lower flip maps the depth-d+1 starting half-gap 2^(d+1)+1 to exactly 2^d+1, without changing the lower excess. Therefore prepending this step embeds the old tape, up to translation, and adds exactly one new rightmost label. After k such prepends, the kth new label, measured in the original relative chart, is

    2^(d+k+2) − 2^(d+1) + 2(k+1),   k≥1.

Indeed the old rightmost label is 2(2^d+1), and subsequent additions are successive gaps 2(2^(d+j)+1). For any odd prime p, restrict k to one phase modulo ord_p(2). The exponential part is then fixed and the linear part advances by a nonzero increment mod p. Thus this launch extension certainly hits every residue within p·ord_p(2) steps. In the first listed depth-105 witness, the leading zero extends the depth-104 witness on exponents (91,90,63,62,57,56,12,11); the next prepend is already vetoed at 3. The second depth-105 witness has different marks and is not that extension.

## Exact replay

Use vals and ob from [the original inverse compiler](./gilbreath-two-lower-inverse-flips-admissible-depth-72.md). The paired automaton below allows a flip only if the next exponent flips with it; pending means exactly that one-step obligation. The relative mod-17 mask tests both initial labels. In the unrestricted audit the pending register is unnecessary and the budget counts single flips.

```js
function paired(d,Budget,M=15015){
const gcd=(a,b)=>b?gcd(b,a%b):a,u=Uint8Array.from({length:M},(_,x)=>gcd(x,M)===1),NN=BigInt(M),ps=[1n];for(let i=1;i<=d;i++)ps.push(2n*ps[i-1]);
const mod=x=>Number((x%NN+NN)%NN),h0=ps[d]+1n,delta=mod(2n*h0),mod17=x=>Number((x%17n+17n)%17n);let A=[], sizes=[];
for(let i=0;i<M;i++)if(u[i]&&u[(i+delta)%M])A.push([i,h0,0n,0,0,"",[],0,1|(1<<mod17(2n*h0))]);
for(let p=d-1;p>=1;p--){
  const S=[],z=ps[p];
  for(let [x,h,D,b,pending,w,F,X,mask] of A)for(const s of [-1n,1n]){
    const h1=h+s*(z+D);if(h1<=0n)continue;const j=(x+2*M-2*mod(h1))%M;if(!u[j])continue;
    const y=(X+34-2*mod17(h1))%17,newMask=mask|(1<<y);if(newMask===131071)continue;
    const w1=w+(s===1n?"1":"0");
    if(pending){if(p>1)S.push([j,h1,D+z,b,0,w1,[...F,p],y,newMask]);}
    else {S.push([j,h1,D,b,0,w1,F,y,newMask]);if(p>2&&b<Budget)S.push([j,h1,D+z,b+1,1,w1,[...F,p],y,newMask]);}
  }A=S;sizes.push(A.length);
}
return {A,sizes};
}
const live=[];
for(let d=103;d<=120;d++){
 const a=paired(d,4).A;
 if(a.some(z=>!ob(vals(d,z[5],z[6])).length))live.push(d);
}
if(live.join()!=="104,105")throw Error("paired bracket");
const unrestricted = new Function(paired.toString().replace(
  "if(pending){if(p>1)S.push([j,h1,D+z,b,0,w1,[...F,p],y,newMask]);}","if(false){}"
).replace(
  "if(p>2&&b<Budget)S.push([j,h1,D+z,b+1,1","if(p>1&&b<Budget)S.push([j,h1,D+z,b+1,0"
)+";return paired;")();
const A=unrestricted(117,8).A;
if(A.length!==27||A.some(z=>ob(vals(117,z[5],z[6]))[0]!==19))throw Error("19 veto");
```

The failure is about a prescribed finite inverse grammar and a predicted rung, not a negative result for Gilbreath's conjecture.
