# Regional caps for the sharp noisy seven-panel Gilbreath certificates

[The sharp adaptive mod-three theorem](shannon-gilbreath-seven-panels-sharp-adaptive-noisy-mod3.md) gives seven attempts for one lie and nine with one lie plus one erasure. These optimum trees can be chosen to bound the work in each of the two disjoint regions separately:
```
                 total worst case     early region cap    late region cap
one lie                    7                 3                  5
one lie + erasure          9                 4                  7
```
The regional caps are simultaneous, not a sum of independent worst cases. The early region uses only the six named sites in the early minimal disagreement set; the late region uses only the thirteen named sites in the later union. No starting residue or exact half-gap is supplied.

Here is an exact upper-bound replay for the stronger game allowing **every superset** of one of the five minimal wrong-apex supports. This monotone enlargement certifies the physical band model, but strict regional lower bounds for the physical model do not follow from it. Within the enlarged game the displayed cap pairs are coordinatewise minimal at those total depths.

For each support keep two live masks: it can still be made compatible with zero or one lie. A zero reply spends a lie for any support containing that location. A one reply spends a lie on the planted transcript, but never forces a lie in a superset because that bit can be added. Erasure consumes an attempt in its named region without changing any consistency mask. Count distinct sites by identical support-membership profiles; only profile 1 is in the early region. The optimality of the total depths in the physical model comes from the linked independent lower-bound tape families, not from the enlarged game.

```js
const T=[1,2,4,10,14,16,24,30], C=[6,2,1,2,2,4,1,1];
function solve(q,e,E,L){
 const memo=new Map();
 function f(c,a,b,z,e,q,E,L){
  if(z>1||!(a|b))return true;
  if(!q)return false;
  const key=[c.join(""),a,b,z,e,q,E,L].join(":");
  if(memo.has(key))return memo.get(key);
  for(let j=0;j<8;j++)if(c[j]&&(j===0?E:L)){
   c[j]--;const Tj=T[j],u=E-+(j===0),v=L-+(j!==0);
   const good=f(c,a&~Tj,(b&~Tj)|(a&Tj),z,e,q-1,u,v)&&
              f(c,a,b,z+1,e,q-1,u,v)&&
              (!e||f(c,a,b,z,e-1,q-1,u,v));
   c[j]++;if(good){memo.set(key,true);return true}
  }
  memo.set(key,false);return false;
 }
 return f(C.slice(),31,0,0,e,q,E,L);
}
const profiles=[];
for(const [q,e] of [[7,0],[9,1]]){
 const P=[];
 for(let a=1;a<=6;a++)for(let b=1;b<=q;b++)if(solve(q,e,a,b)&&!P.some(([x,y])=>x<=a&&y<=b))P.push([a,b]);
 profiles.push(P)
}

if(JSON.stringify(profiles)!=="[[[3,5]],[[4,7]]]")throw Error("regional caps");
```

This describes where the feedback saves reads: the two separate regions never need to spend their simultaneous individual caps on a worst permitted transcript.
