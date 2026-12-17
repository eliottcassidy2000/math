# Ten units is the exact threshold for an infinite cap-five return on 7#

The [one-zero Pascal return](https://github.com/eliottcassidy2000/math/blob/b5a047f88516fbab96332fb2de2bb4c7ace95687/research/littlewood-gilbreath-third-deficit-rule90-return-horizons.md) is finite on this wheel. Two carefully placed zeros behave differently: there is a cap-five half-gap word, all visits coprime to 105 in half-coordinate, with cumulative edge drive **S_r=3r−7 for every r≥30**. Thus the difference from the local upper bound 3r+3 stays exactly ten indefinitely. The longest word with at most nine units of loss has **62** entries, so ten is sharp. This is a wheel-admissible walk, not a complete wheel gap sequence and not a claim about consecutive primes.

## Construction and exact proof

Start at x=52 modulo 105. The first four half-gaps are 1545. Then repeat this 64-gap block:

```
4323454543234545432123451515454323454543234545432123432151512123
```

It sums to 210, so checking its first copy and the four-gap prefix certifies all vertex residues on 7#. The first two edge values are 1 and 4, costing four units against 5 and 4. The second-fold row has entries 3 times a binary sequence, namely
```
x_i = [i=0] XOR [(i & 27)=26], i>=0.
```
Here 27=26 OR 1. The indicator is the XOR of the two Pascal columns at offsets 26 and 27, by the bit-subset rule. The equality is verified over the four-gap preperiod and one period, since both sides have periodic tails with periods dividing 64. Fold propagation is now exactly XOR. The Pascal diagonal read is its own inverse over F_2: the convolution of two lower Pascal transforms multiplies the entry (i,j) by 2^(i−j), which vanishes unless i=j. Therefore the bounded edge after fold 2 is always 3, except for zeros at full fold indices 28 and 29. Those zeros cost six additional units. At r=30 both zeros have been read, proving the formula for all later r. The cap-five word does not end in an almost-periodic guess: the periodic state and the two Pascal columns certify every future edge.

The 64-gap block advances 210, a unit mod 11, so the same periodic word cannot survive the 11# wheel regardless of starting residue mod 11. This obstruction is specific to the constructed word; it is not by itself a uniform bound on 11#.

## Sharp finite check below ten

The last feasible lengths for deficit budgets 0 through 9 on 7# are
```
32, 32, 32, 33, 34, 35, 60, 60, 60, 62.
```
The jump from 35 to 60 at six is also real: the maximizing words at exact cost six have two consecutive zeros at folds 30 and 31, before the further modification at ten. On 11# the corresponding lengths are 22,23,24,25,26,26,27,27,28,29. On 13# and 17# they are 21,21,21,21,22,22,22,22,22,24.

The census maintains the last right diagonal. Appending half-gap j starts its new diagonal at j, then iterates absolute differences against the old diagonal to obtain the new edge value. On the mod-3 wheel the bounds 5,4,3,3,... make the losses nonnegative, so a rejected prefix can never reenter. At 7# the budget-nine traversal exhausts after 9,230 visited prefixes (including empty seeds). All lists below are checked by exhaustion; the infinite result is instead proved by the block and Pascal identity.

```js

function run(P,B) {
 const good=new Uint8Array(P);for(let x=0;x<P;x++)good[x]=[3,5,7,11,13,17,19,23].every(p=>P%p||x%p);
 const out=Array.from({length:B+1},()=>({n:0,ret:0}));const word=[],D=[new Uint8Array(1000)];
 let start,visits=0;
 const record=(def,n,ret)=>{
  const o=out[def];if(n>o.n){o.n=n;o.w=word.slice(0,n).join('');o.x=start;}
  if(ret&&n>o.ret){o.ret=n;o.rw=word.slice(0,n).join('');o.rx=start;}
 };
 function walk(x,n,def,drop,ret){
  if(n>999 || ++visits>1e8)throw Error('size limit');
  const a=D[n],b=D[n+1]??(D[n+1]=new Uint8Array(1000));
  for(let j=1;j<=5;j++){
   const z=(x+j)%P;if(!good[z])continue;
   b[0]=j;
   for(let k=1;k<=n;k++)b[k]=Math.abs(a[k-1]-b[k-1]);
   const e=b[n],loss=n===0?5-e:n===1?4-e:3-e,d=def+loss;
   if(d>B)continue;
   if(loss<0)throw Error('bound');
   word[n]=j;const R=ret||(n>=2&&drop&&e===3);
   record(d,n+1,R);walk(z,n+1,d,drop||n>=2&&e<3,R);
  }
 }
 for(start=0;start<P;start++)if(good[start])walk(start,0,0,false,false);
 for(let j=1;j<=B;j++){
  if(out[j-1].n>out[j].n){let {n,w,x}=out[j-1];Object.assign(out[j],{n,w,x});}
  if(out[j-1].ret>out[j].ret){let {ret,rw,rx}=out[j-1];Object.assign(out[j],{ret,rw,rx});}
 }
 return {P,visits,out};
}

const expected=[
 [32,32,32,33,34,35,60,60,60,62],
 [22,23,24,25,26,26,27,27,28,29],
 [21,21,21,21,22,22,22,22,22,24],
 [21,21,21,21,22,22,22,22,22,24]
];
for(const [i,p] of [105,1155,15015,255255].entries())
 if(String(run(p,9).out.map(x=>x.n))!==String(expected[i]))throw Error('finite threshold');
const pre="1545",per="4323454543234545432123451515454323454543234545432123432151512123";
const gaps=[...(pre+per+per)].map(Number);let x=52;
for(const g of gaps){x=(x+g)%105;if([3,5,7].some(p=>x%p===0))throw Error('wheel');}
if([...per].reduce((s,g)=>s+Number(g),0)!==210)throw Error('sum');
for(let i=0;i<pre.length+per.length;i++){
 const v=Math.abs(Math.abs(gaps[i]-gaps[i+1])-Math.abs(gaps[i+1]-gaps[i+2]));
 if(v!==3*((i===0?1:0)^((i&27)===26?1:0)))throw Error('pascal');
}
```
