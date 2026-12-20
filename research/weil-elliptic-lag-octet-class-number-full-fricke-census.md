# Complete class-number census of rational elliptic lag octets

[The reflected-octet count](https://github.com/eliottcassidy2000/abstract-structures/blob/641cc0606023ef61576af5f8539e73dcd560125f/abstract-concepts/elliptic-lag-reflected-octet-class-number-count.md) finds one nonsplit class via rational Legendre parameters. The other classes can also be counted: the lag coordinate is precisely an affine chart of the **level-two Fricke supersingular polynomial**, so the two classical class numbers control the full rational-octet census. No elliptic trace or global BSD claim is needed for the quotient count.

Let p≥5, let h₁,h₂ be the class numbers of Q(√−p), Q(√−2p), and put ε=1 if p≡3 mod4 and ν=1 if p≡5 or 7 mod8 (zero otherwise). The generic rational B-roots have the following Frobenius classes. Column ab denotes the central involution and the last column denotes the signs (+,−).

| p mod 8 | split | ab | (−,−) | (+,−) |
|:--|--:|--:|--:|--:|
| 1 | 0 | h₁/4 | 0 | h₂/4 |
| 3 | 0 | 0 | (3h₁−1)/2 | (h₂−2)/4 |
| 5 | 0 | (h₁−2)/4 | 0 | (h₂−2)/4 |
| 7 | (h₁−1)/2 | 0 | (h₁−1)/2 | (h₂−4)/4 |

In particular the nonsplit double-square case **never occurs when p≡3 mod4**. The count in the last column is (h₂−2ε−2ν)/4. The fourth pair of signs (−,+) was already excluded by the order-four obstruction.

## Recognize both modular coordinates

Set w=(h−1/h)² and B=w+16/w. The [unordered j-pair formula](https://github.com/eliottcassidy2000/math/blob/7d637970c82050b0f0844defb836b2200d5ac61c/research/euler-elliptic-tournament-lag-j-pair.md) gives j=256(w+1)³/w. Define Y=64+256/w; direct substitution gives j=(Y+192)³/(Y−64)², Nakaya's equation (6) for the level-two coordinate. Over the algebraic closure every such Y with supersingular j arises this way: w is finite nonzero (Y=64 is a pole), and the quadratic for λ with w=λ²/(1−λ) has no root 0 or 1. Thus the rational Y count is exactly the rational w count. In the Fricke coordinate,
  
    X = Y²/(Y−64) = 16(B+8).

This identification is also visible directly in [Gauss's period transform](https://github.com/eliottcassidy2000/math/blob/af393079f83bc556c8bd330037a8509846fa87c4/research/gauss-elliptic-lag-quotient-quartic-hypergeometric.md). Under X=16(B+8) its hypergeometric argument becomes 256/X and its parameter is 3/8−(ε−2ν)/4. Compare [Nakaya, Definition 1](https://arxiv.org/pdf/1809.02363#page=3): his polynomial is precisely the generic quotient times the two exceptional linear factors X^ε(X−256)^ν, with the monic coordinate renormalization 16^⌊p/8⌋ absorbed in the generic part. These factors correspond to B=−8,+8 respectively.

For generic rational B, the two w are rational iff χ((B+8)(B−8))=+1. They contribute two distinct rational Y; at the exceptional B there is one each, and a nonrational B cannot contribute a rational Y. Therefore the three classes with rational w (split, ab, and double nonsquare) sum to (L₂−ε−ν)/2, where L₂ counts the rational level-two Y-roots. The mixed sign class with nonsplit w is all that is left, since (−,+) cannot occur.

Nakaya's Theorem 6 and Proposition 1 give L₂=C h₁/4 with C=2+(1−χ(−1))(4+χ(−2)); Theorem 4 gives L₂*=C h₁/8+h₂/4. The generic rational count is L₂*−ε−ν. Subtracting the w-split part gives the last column. Subtracting the known split and double-nonsquare counts from the w-split part gives the central column. This is an application of the classical class-number results, not a new proof of them.

## Splitting consequence and checks

By [Nakaya's Theorem 5](https://arxiv.org/pdf/1809.02363#page=3), every quotient value B is rational exactly at the odd primes p≥5 dividing the order of the Baby Monster: 5, 7, 11, 13, 17, 19, 23, 31, 47. This is **not** complete splitting of the named lag polynomial. For example p=47 has five rational generic B values, but only two have all eight lag lifts rational. The replay independently checks the four columns at 167 primes up to 1009, evaluating the quotient by the hypergeometric recurrence and computing class numbers by reduced forms.

Compare the [tournament scaffold Burnside ledger](https://github.com/eliottcassidy2000/math/blob/6e85ac32e58e41d8a84f62121d03547ebc7e4981/05-knowledge/results/chanpak_h9_cycle_metagraph_20261114/PACKING_BURNSIDE.md) for fixed marks versus orbit counts, [Toda's named clocks](https://github.com/eliottcassidy2000/math/blob/4ae998b6dcaafe081d56cbaf3bd011bbd7890e0b/research/toda-affine-vertex-marked-clocks-at-every-modulus.md) for an observable that loses a return action, and the [wired tensor hexagon](https://github.com/eliottcassidy2000/math/blob/330c78fad82890eb3f2026e0e567236eaae27b73/research/moonshine-wired-open-leg-cycle-digit-dp-and-hexagon-obstruction.md) for a quotient that hides an incompatibility between two reads. The parallels concern retained labels, not elliptic algorithms or ranks.

```js
function replay(){
function H(D){let z=0;for(let a=1;3*a*a<=-D;a++)for(let b=-a;b<=a;b++){let v=b*b-D;if(v%(4*a))continue;let c=v/(4*a);if(c>=a&&!((a===c||Math.abs(b)===a)&&b<0))z++;}return z;}
const out=[],full=[];let n=0;
for(let p=5;p<=1009;p+=2){
 let prime=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){prime=false;break;}if(!prime)continue;
 const mod=x=>(x%p+p)%p,chi=new Int8Array(p).fill(-1),root=new Int32Array(p).fill(-1),inv=new Int32Array(p);
 chi[0]=0;root[0]=0;inv[1]=1;for(let i=2;i<p;i++)inv[i]=mod(-Math.floor(p/i)*inv[p%i]);
 for(let i=1;i<p;i++)chi[mod(i*i)]=1,root[mod(i*i)]=i;
 const eps=p%4===3?1:0,nu=[5,7].includes(p%8)?1:0,m=Math.floor(p/8),
 gamma=mod((3-2*eps+4*nu)*inv[8]),C=[1];
 for(let j=0;j<m;j++)C.push(mod(mod(C[j]*(j-m))*mod((j+gamma)*mod(inv[j+1]*inv[j+1]))));
 let c=[0,0,0,0];
 for(let B=0;B<p;B++){
  if(B===mod(8)||B===mod(-8))continue;
  const z=mod(16*inv[mod(B+8)]);let t=0;for(let j=m;j>=0;j--)t=mod(t*z+C[j]);if(t)continue;
  let s=chi[mod(B+8)],r=chi[mod(B-8)];
  if(s===-1&&r===1)throw Error("forbidden");
  if(s===1&&r===-1)c[3]++;
  if(s===-1&&r===-1)c[2]++;
  if(s===1&&r===1){const w=mod((B+root[mod((B+8)*(B-8))])*inv[2]);if(chi[mod(w+4)]===1)c[0]++;else c[1]++;}
 }
 let h=H(eps?-p:-4*p),h2=H(-8*p),want=[p%8===7?(h-1)/2:0,eps?0:(h-2*nu)/4,p%8===3?(3*h-1)/2:p%8===7?(h-1)/2:0,(h2-2*(eps+nu))/4];
 if(c.join()!==want.join())throw Error(JSON.stringify([p,c,want]));
 if(c.reduce((a,b)=>a+b,0)===m)full.push(p);
 if([23,31,47,71,89].includes(p))out.push([p,c]);
 n++;
}
return {n,full,out};
}
const r=replay(),expected={"n":167,"full":[5,7,11,13,17,19,23,31,47],"out":[[23,[1,0,1,0]],[31,[1,0,1,1]],[47,[2,0,2,1]],[71,[3,0,3,0]],[89,[0,3,0,2]]]};
if(JSON.stringify(r)!==JSON.stringify(expected))throw Error(JSON.stringify(r));
```
