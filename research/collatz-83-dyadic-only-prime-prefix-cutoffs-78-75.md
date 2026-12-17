# Dyadic-only late primes prune the two length-83 prefixes at 78 and 75

Use the two [dyadic-only carry gates](https://github.com/eliottcassidy2000/math/blob/ac44c8e400a6e98ef3fc556376e5bc8c32949c54/research/collatz-fixed-83-residual-sharp-prime-and-dyadic-carry-prefilter.md) together with the [exact endpoint dyadic guard](https://github.com/eliottcassidy2000/math/blob/8103fb80f6d8f1e75625f3f460f1568c363f8d57/research/collatz-fixed-ascent-83-shortest-two-prime-prefix-vetoes.md). These are two different binary conditions: the guard asks whether an endpoint is a 2-adic square on some rung; the gate asks whether it is a square at an odd prime on any exponent compatible with the old dyadic mark. No ternary exponent lift and no original odd-prime Pell mark are used by either gate.

| Residual tape | Final odd count requirement | Single gate | Sharp prefix cutoff | Survivors one move earlier |
|---|---|---:|---:|---:|
| First | 54 | 131071 | 78 | 1 |
| First | Any meeting the slope bound | 131071 | 79 | 2 |
| Second | 54 | 51199 | **75** | 4 |
| Second | Any meeting the slope bound | 51199 | 79 | 1 |

In the fixed-54 second row family, the new cutoff 75 leaves eight moves unread, rather than five at the prior two-linked-gate cutoff 78. With unrestricted admissible counts the first branch improves from 80 to 79. These counts ignore additional legality constraints, so earlier surviving suffixes do not establish genuine square rivals. Even adding the other three late gates (the other dyadic-only prime and the two original linked late primes) does not improve these four cutoffs. The fixed (32,32) pair and overall inverse-length bound are unchanged.

## Replay

Use `dyad`, `pow3`, and `rr` from the pinned endpoint-guard note. The two squared-coordinate lists are certified in the pinned carry-gate note; both lists apply to every formal suffix on landing four, not just the original tape. For a completed (length, odd count, carry) triple, recompute the normalized affine coefficients, rather than substituting the old final carry at a different odd count.

```js
function gate(p, ys, h, c) {
 const q=BigInt(p), md=a=>Number((a%q+q)%q);
 const H=pow3[h], P=14755320499n,J=pow3[20],K=92064214136n;
 const a=27n*((1n<<83n)+H), b=c-7n*H,F=16n*H*P;
 if(!gate.sq)gate.sq=new Map;
 if(!gate.sq.has(p)){
   const sq=new Uint8Array(p);for(let x=0;x<p;x++)sq[x*x%p]=1;
   gate.sq.set(p,sq);
 }
 const u=md(F*8n*J*a),v=md(F*(a*K+16n*b*P));
 return ys.some(y=>gate.sq.get(p)[(u*y+v)%p]);
}
function count(t,j,fixed,p,ys){
 const w=t.t[4];let h=0,c=-14n,n=0,s=0;
 for(let i=1;i<j;i++){c*=2n;if(w[i]==="1")c-=pow3[h++];}
 function walk(k,h,c){
   if(h+k<53||(fixed&&(h>54||h+k<54)))return;
   if(k){walk(k-1,h,2n*c);walk(k-1,h+1,2n*c-pow3[h]);return;}
   if(!dyad(83,h,c))return;
   n++;if(gate(p,ys,h,c))s++;
 }
 walk(83-j,h,c);return [n,s];
}
const results=[];
for(const [i,f,p,V,j] of [
 [0,true,131071,[70302,92265],78],[0,false,131071,[70302,92265],79],
 [1,true,51199,[16494,10296],75],[1,false,51199,[16494,10296],79]
])results.push([count(rr[i],j-1,f,p,V),count(rr[i],j,f,p,V)]);
if(JSON.stringify(results)!=="[[[2,1],[1,0]],[[4,2],[2,0]],[[7,4],[2,0]],[[2,1],[1,0]]]")throw Error("joint ledger");
```
