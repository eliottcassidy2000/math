# A short first-drop pair must have one drop at depth three

For the [global span problem](https://github.com/eliottcassidy2000/math/blob/3fc78eade57431864e843be125b9abfdfbd02fcd/research/gilbreath-first-drop-minimum-span-over-all-physical-shifts.md), the two possible types near minimum are depths **2 and 3** or depths **3 and 4**. The type 2 and 4 is not merely absent from the optimum table: any such pair needs **combined half-span at least 8q/3**. The proof needs only one shared zero/nonzero bit from the valuation triangle in addition to the endpoint controls and dyadic congruence.

## A forced depth from one interior equality

For starts at least three gaps apart, normalize the two five-gap rows in either order as
```
A = (a,b,q+x,y,e),     B = (a,b,x,q+y,e).
```
If half-span S<8q/3, a larger transfer magnitude |δ|≥2q is impossible because the two long entries alone cost at least 4q+2. Thus the displayed q is exact. With R=max(a,b,x,y,e), one has S≥2q+2R. Indeed at start separation 5 or later every small mark is charged at least twice, and at shift 4 the common gap sets e=a, which is still charged three times. At shift 3 the only short order is A first with y=a,e=b; in the other order a=q+y, already forcing excess ≥q. In the short order the excess is 3a+3b+2x. Separations one and two are excluded by the [shared-gap ceiling](https://github.com/eliottcassidy2000/math/blob/4aae3828dd828b30e397e149210be68c5b35006b/research/gilbreath-maximal-overlap-five-gap-first-drop-controls.md).

Thus q>3R. Put P=b−a≥a, by the delayed drop control. In the left edge of A the depth-two entry is `q+x−2b+a`, strictly greater than P. At depth three it is smaller by `|b−y|`, still positive because q>3R. This is a strict drop unless b=y. But b=y gives **zero** at A's middle comparison (depth two, second cell), while the corresponding cell of B is `q+y−x−|x−b|>0`. Equality of the valuation triangles, or just equality of that one zero flag, excludes it. Therefore A first drops at depth three. This argument does not use prime-tuple admissibility and explains the third-depth preference before any sieve.

## Sharp conditional-on-type admissible spans

For s≥12, q=2^s, the separate minimum physical spans are 4q plus twice the respective excess below:

| s mod 12 | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| depths 2 and 3 | 35 | 26 | 32 | 26 | 35 | 26 | 34 | 26 | 35 | 26 | 34 | 26 |
| depths 3 and 4 | 38 | 27 | 40 | 36 | 34 | 27 | 40 | 38 | 34 | 27 | 40 | 38 |

In particular **only** the depth-three/four type wins at exponent residues 4 and 8. Everywhere else only the depth-two/three type wins. The bounded-box replay below finds witnesses for each row, making its excess cap 40 sufficient. The previous [all-separation compression](https://github.com/eliottcassidy2000/math/blob/3fc78eade57431864e843be125b9abfdfbd02fcd/research/gilbreath-first-drop-minimum-span-over-all-physical-shifts.md) and affine Taylor sign stabilization still apply. One bridge suffices for testing span because deleting any extra named prime sites inside it preserves admissibility. At most twelve named sites enter, so the raw sieve period is 60 in the exponent.

The new invariant is a live zero flag, not the multiplicity counts from the [signed histogram telescope](https://github.com/eliottcassidy2000/math/blob/6a6a0efce0b625175ecb6799dbecd826ce302a4f/research/gilbreath-mixed-signed-packet-depth-profile-recovers-valuation-histogram.md). It is an unsigned counterpart to the [marked endpoint rank pin](https://github.com/eliottcassidy2000/math/blob/8e76e8ef7c5b258482a862b30132800190bb597a/research/fermat-lonely-runner-shifted-crt-window-smith-and-endpoint-pins.md): the coarse overlap may allow an equality, while the live marked cell rules it out. The clock bound is a positive-integer statement, while the span table adds the joint prime-tuple sieve. Neither asserts actual prime occurrence for each large precision.

```js
const q=4096,K=40;
function T(x){let A=[x];while(x.length>1){x=x.slice(1).map((u,i)=>Math.abs(u-x[i]));A.push(x)}return A;}
function v(x){if(!x)return Infinity;let k=0;while(x%2===0){k++;x/=2}return k;}
function hit(A){return A.findIndex((x,i)=>i>0&&x[0]<A[i-1][0]);}
const P=[];
function put(C,k,W){if(C>K)return;const A=[[0,0]];for(const[u,v]of W){const [a,b]=A.at(-1);A.push([a+u,b+v]);}P.push([C,k,A]);}
for(let a=1;a<=K;a++)for(let b=2*a;b<=K;b++)
for(let x=1;2*(a+b+x+2)-a<=K;x++)
for(let y=1;2*(a+b+x+y+1)-a<=K;y++)
for(let e=1;2*(a+b+x+y+e)-a<=K;e++){
 let A=T([a,b,q+x,y,e]),B=T([a,b,x,q+y,e]),d=hit(A),k=hit(B);
 if(d<2||k<2||d===k||!A[d][0]||!B[k][0]||A.some((r,i)=>r.some((u,j)=>v(u)!==v(B[i][j]))))continue;
 if(d!==3)throw Error("short depth");
 const C=2*(a+b+x+y+e),X=[[0,a],[0,b],[1,x],[0,y],[0,e]],Y=[[0,a],[0,b],[0,x],[1,y],[0,e]];
 if(y===a&&e===b)put(C-a-b,k,[...X,...Y.slice(2)]);
 for(const [A,B] of [[X,Y],[Y,X]]){
  if(e===a)put(C-a,k,[...A,...B.slice(1)]);
  put(C,k,[...A,...B]);
  for(let g=1;C+g<=K;g++)put(C+g,k,[...A,[0,g],...B]);
 }
}
const W={2:[35,26,32,26,35,26,34,26,35,26,34,26],4:[38,27,40,36,34,27,40,38,34,27,40,38]};
for(let s=0;s<60;s++){
 let out={2:Infinity,4:Infinity};
 for(const [C,k,A] of P){
  if(C>=out[k])continue;
  if([3,5,7,11].some(p=>{let t=1;for(let i=0;i<s;i++)t=2*t%p;return p<=A.length&&new Set(A.map(([a,b])=>(a*t+b)%p)).size===p;}))continue;
  out[k]=C;
 }
 if([2,4].some(k=>out[k]!==W[k][s%12]))throw Error([s,out]);
}
```
