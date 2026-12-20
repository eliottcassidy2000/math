# The 65 two-gap bands have an alternating-suffix radius law

[Heraclitus's affine replay](https://github.com/eliottcassidy2000/math/blob/80b878e4ac8bb28252b8ca428ec2143b1e5ffb83/research/heraclitus-gilbreath-row129-two-terminal-input-affine-bands.md) gives 1,118 final inputs in 65 bands for each synthetic penultimate half-gap u>=92, when the earlier prime ancestry is frozen through 80,420,113. The bands are determined by two scalar prefix/suffix ledgers: there is no need to propagate the 1,118 affine points.

Let B be the frozen right-ending diagonal, S_i=sum_(j<i) B_j, and A_i=sum_(j<=i) S_j. For each even i=0,2,…,128 define
```
R_i = 1 + B_(i+1) + B_(i+3) + ... + B_127 .
```
Then band i consists precisely of final inputs with step two from
```
(i+1)u − A_i − R_i     through     (i+1)u − A_i + R_i.
```
It follows that 1,118 = 130 + sum_(j=0)^63 (j+1) B_(2j+1); the weighted diagonal sum is 988. This explains why the widths are driven by the odd-index diagonal alone, although the band centers depend on all the indices.

## Why the scalar rule works

For u>=92 the first synthetic append has diagonal C_i=u−S_i through i=128. Reverse the second append from value 1; each step takes C_i±y, retaining nonnegative preimages. Once a preimage has slope at least two as an affine function of u, the minus branch cannot return: the candidate exceeds the next C_i. Here this is certified directly on the lower endpoint of each band, by the scalar inequality in the replay below. A slope-one packet is born only from slope zero at even i. If the slope-zero packet just before that step is Y, its offsets become −S_i±Y. One further backward step makes the new slope-zero packet B_(i−1)±Y restricted to nonnegative values. Starting with Y={1}, it remains an unaliased parity interval from its parity's first nonnegative point up to R_i: at each update B_(i−1)≤R_i+1, so the two reflected halves have no missing intermediate mark. The other outgoing branch increases slope and subsequently only adds C_j. This gives the center shift −A_i and leaves the radius unchanged after birth.

This is a finite ancestry identity, not a bound for arbitrary prime histories. For an arbitrary frozen diagonal the two halves can leave a gap: for example reverse increments 4,4 starting from {1} give first {3,5} and then {1,7,9}. The interval condition in this specific ancestry is doing real work.

```js
function prime(z){if(z%2===0)return z===2;for(let p=3;p*p<=z;p+=2)if(z%p===0)return false;return z>1;}
const P=[80420113];for(let z=P[0]-2;P.length<141;z-=2)if(prime(z))P.push(z);
P.reverse();let g=P.slice(1).map((p,i)=>(p-P[i])/2),B=[];
for(;g.length;g=g.slice(1).map((x,i)=>Math.abs(x-g[i])))B.push(g.at(-1));
const S=[0];for(let i=0;i<128;i++)S.push(S.at(-1)+B[i]);
let R=[],rad=1,weighted=0;
for(let i=128;i>=0;i-=2){
 R[i]=rad;if(i){const b=B[i-1];if(b>rad+1)throw Error("hole");rad+=b;weighted+=(i/2)*b;}
}
let branch=1,positive=0;
for(let i=0;i<=128;i++){
 if(!(i&1))positive=Math.max(positive,S[i]+R[i]);
 let A=0;
 for(let k=i+1;k<=128;k++){
  A+=S[k];const m=k-i;
  if(!(k&1)&&m>=2)branch=Math.max(branch,Math.floor((A+R[k]-S[i])/(m-1))+1);
 }
}
let C=0,prev=-Infinity,minGap=Infinity,count=0;
for(let i=0;i<=128;i++){
 C+=S[i];if(i&1)continue;
 const lo=(i+1)*92-C-R[i],hi=(i+1)*92-C+R[i];
 minGap=Math.min(minGap,lo-prev);prev=hi;count+=R[i]+1;
}
if(positive!==90||branch!==92||minGap!==4||count!==1118||weighted!==988)throw Error("ledger");
```
