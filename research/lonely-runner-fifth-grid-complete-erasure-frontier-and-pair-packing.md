# The complete erasure frontier of the normalized fifth grid

On the six coherent lift fibers from the [normalized fifth-grid bank](https://github.com/eliottcassidy2000/math/blob/ec84e82d7d1259bf6e69d25d0e522a63802211f3/research/lonely-runner-fifth-grid-normalized-probe-banks-five-and-seven.md), let c(d) be the minimum number of qualifying odd numerator sign pairs at margin d/512. The optimum margin after s adversarial erasures, using the full grid, is the largest d with c(d)>s. Here is the entire positive profile; entries in each line run from left to right in increasing d.

    d= 1..10: 128 120 118 110 98 90 88 80 62 56
    d=11..20: 55 49 43 38 38 33 33 32 32 30
    d=21..30: 24 22 22 20 12 12 12 10 8 7
    d=31..42: 6 5 5 4 4 3 2 2 1 1 1 0

For 0, 1, 2, 3, and 4 erasures the sharp numerators are **41, 38, 36, 35, 33**. Five erasures already drop below the original 1/16 target: the sharp numerator is 31. At four erasures the 32 and 33 targets coincide, since they give exactly the same good sets (the replay compares the literal good sets for all coherent lifts). No claim is made about times outside the fifth grid.

At any sharp threshold where c(d)=s+1, the unnormalized fixed bank needs **all 128 sign pairs**. One lift has exactly s+1 successful pairs. If the bank misses a pair, a common odd dilation of that lift sends a member of its support to the missing pair. Its intersection with the bank then has at most s members. All odd speed dilations respect the previous-grid failure conditions and act transitively on time pairs. This applies in particular to all five highest thresholds just listed.

## Independent direct certificate for the 50 at one erasure

The [existing 50-bank result](https://github.com/eliottcassidy2000/math/blob/main/research/lonely-runner-fifth-grid-one-erasure-sharp-margin-fifty.md) uses a search to lower-bound the residual bank. The lower bound has a short packing certificate instead. All 40 two-witness supports force a union of 24 numerators F. Every other support either already has two members of F or has one member and leaves a residual support. The 26 residual pairs below are disjoint and each occurs as the *entire* residual set. They demand 26 further times. The replay checks one completion with 26 times; no hitting-set search is needed.

```js
const seeds=[[127,11,15,27,100,29,84,46,51,76,73,57,40,8,24],[1,11,113,27,100,29,84,46,77,76,73,57,8,40,24],[1,117,113,27,100,29,84,46,77,76,73,57,8,40,24],[127,11,15,101,100,99,84,46,51,76,55,71,40,24,8],[127,117,15,101,100,99,84,46,51,76,55,71,40,24,8],[1,117,113,101,100,99,84,46,77,76,55,71,40,24,8]];
const expected=[128,120,118,110,98,90,88,80,62,56,55,49,43,38,38,33,33,32,32,30,24,22,22,20,12,12,12,10,8,7,6,5,5,4,4,3,2,2,1,1,1,0];
const F=[3,25,39,41,53,59,69,75,87,89,103,125,131,153,167,169,181,187,197,203,215,217,231,253], extra=[73,183,55,201,29,227,99,157,1,255,127,129,83,173,45,211,11,117,139,245,47,81,175,209,27,101];
const pairs=[[83,121],[7,211],[79,139],[145,157],[61,73],[1,193],[15,81],[189,201],[175,241],[63,255],[57,173],[11,49],[101,155],[47,243],[21,29],[207,245],[13,209],[117,135],[99,149],[127,239],[129,191],[45,71],[27,229],[55,67],[227,235],[183,195]];
const P=Array.from({length:128},(_,i)=>1n<<BigInt(i)), all=(1n<<128n)-1n;
const bit=t=>1n<<BigInt((t-1)/2), mask=A=>A.reduce((x,t)=>x|bit(t),0n);
const count32=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
const pop=x=>[0n,32n,64n,96n].reduce((s,k)=>s+count32(Number((x>>k)&0xffffffffn)),0);
let d32;
for(let d=1;d<=42;d++){
 const bad=Array.from({length:512},(_,v)=>P.reduce((s,h,i)=>{
   const x=v*(2*i+1)%512;return Math.min(x,512-x)<d?s|h:s;
 },0n));
 if(d===32)d32=bad;
 let min=129,F2=0n,E=new Set, pairCount=0;
 for(const row of seeds){
   let L=[0n];for(const v of row)L=L.map(x=>x|bad[v]).concat(L.map(x=>x|bad[v+256]));
   if(d===33){let R=[0n];for(const v of row)R=R.map(x=>x|d32[v]).concat(R.map(x=>x|d32[v+256]));
    if(!R.every((x,i)=>x===L[i]))throw Error("32/33 differs");}
   for(const v of L){const x=all^v,k=pop(x);min=Math.min(min,k);if(d===38)E.add(x);}
 }
 if(min!==expected[d-1])throw Error("margin "+d+" "+min);
 if(d!==38)continue;
 const f=mask(F),u=mask(extra), residual=new Set();
 for(const x of E){
  if(pop(x&(f|u))<2)throw Error("upper bank");
  if(pop(x)===2){F2|=x;pairCount++;}
  if(pop(x&f)===1)residual.add(x&~f);
 }
 if(F2!==f||pairCount!==40||pop(f)!==24||pop(f|u)!==50)throw Error("forced bank");
 let used=0n;
 for(const pair of pairs){const p=mask(pair);if((used&p)||!residual.has(p))throw Error("residual packing");used|=p;}
 if(pairs.length!==26)throw Error("packing count");
}
```

Three prior mechanisms: the [Gilbreath two-hit wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/promote-multi-hits-then-match-distinct-prime-colors.md) keeps the residual demand after a forced mark; the [four-coset last-zero proof](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/noisy-adaptive-probes-last-required-zero.md) separates erased observations from noisy rereads; [Paley phase normalization](https://github.com/eliottcassidy2000/math/commit/fb335bd639a9dc765c7156baa89b84d910030f5c) keeps the common dilation so a normalized gauge is not mistaken for an absolute bank.
