# The depth-two/four pair has an exact span and a forced shared zero

For the same five-gap controls as in the [short-type theorem](https://github.com/eliottcassidy2000/math/blob/3f803a9f8e352632a405419f841dcd5df3d2268a/research/gilbreath-short-overlap-forces-depth-three-and-type-spans.md), now require drops specifically at depths 2 and 4. Among jointly admissible tapes, allowing all relative start positions, the exact minimum **combined half-span** for q=2^s, s≥12, is
```
9q/2 + H_s
s mod 12 :  0  1  2  3  4  5  6  7  8  9 10 11
H_s      : 18 33 30 39 18 33 36 30 18 35 30 30
```
This proves the leading coefficient in [Euler's explicit 9q/2+18 construction](https://github.com/eliottcassidy2000/math/blob/2807fafc7dbce456516beadee54b64d67567c14f/research/gilbreath-admissible-depth-two-four-exact-transfer-family.md) is best possible, and gives exact optima for the other phases. Physical spans are twice these numbers. No actual-prime occurrence is asserted.

## The shared zero is forced near the optimum

It suffices to classify half-span S≤9q/2+39: the replay supplies an admissible upper witness within that cap in every phase. The two changed positions are distinct physical gaps in the two windows (start indices differ by at least three). Transfer magnitude at least 3q would cost at least 6q+2 in the two long gaps alone. For transfer 2q the [8q/3 lower bound](https://github.com/eliottcassidy2000/math/blob/3f803a9f8e352632a405419f841dcd5df3d2268a/research/gilbreath-short-overlap-forces-depth-three-and-type-spans.md) applied at precision 2q gives ≥16q/3, already above the cap. Hence the transfer magnitude is q. In some order write
```
A=(a,b,q+x,y,e),  B=(a,b,x,q+y,e),  P=b−a≥a.
```
Let u=|q+x−b|, u'=|x−b|, and J=||q+x−y|−u|, J'=||q+y−x|−u'|. These are the second depth-one and second depth-two cells on the two tapes, respectively. For a depth-four first drop, its left depth-two value L must satisfy L≥P, and its middle depth-two cell J must either vanish or be ≥2L. A depth-two first drop instead requires 0<L<P.

First exclude the start shift three. If B comes first, its fourth gap q+y is a, its final gap is b, and S≥2q+a+3b≥9q. If A comes first, y=a,e=b. If A drops first at depth four then J≤|b−a|=P, so J=0; as b≠a, this implies q+x=(a+b)/2. The shared zero gives J'=0, so either b=q+a or 2x=q+a+b. The second contradicts q+x=(a+b)/2, while the first gives a=q/2+x and S≥8q. If B has the depth-four drop, u' must be zero or ≥2P. The latter would require x≥b+2P, making A's depth-two value too large for a drop. Thus x=b, but then J'=|q−P| lies strictly between 0 and P because A drops at two. Again impossible.

For shift at least four, put T=a+b+x+y. The charged half-span is ≥2q+2T, even with a shared final/initial gap (then e=a). So T≤5q/4+39/2.

* B cannot have the depth-four drop. As above u'=0 forces x=b. Since A drops at two, P>q/2. If J'=0 then b=q+y, giving T≥2q. Otherwise the no-drop condition J'≥2P forces y≥b+2P−q>b. Thus T>3b>3q/2. Both contradict the cap.
* Hence A drops at four. If b≥q+x, then u=b−q−x≪P under the cap: u≤q/4+39/2 and P≥3q/4−39/2. To avoid a drop at two u must be 0. Then J=|b−y|≤T<2P, so J=0, which would force y=b≥q and violate the cap. Thus u=q+x−b>0. Avoiding a depth-two drop now means u≥2P, giving b≤(q+x+2a)/3 and L=q+x−2b+a.
* If J≥2L and y≤b, then b−y≥2L≥2P≥b, contrary to y>0. If y>b, then y≥b+2L and T≥2q+3x−2b+3a≥4q/3, above the cap. Therefore J=0. Either y=b or b+y=2(q+x); the latter exceeds the cap. From y=b and the shared zero J'=0 one gets x=b+q/2.

Finally B's depth-two drop implies P>q/4, so on writing `b=q/4+B_0` we have `B_0≥a+1`. Thus all contenders have the **forced** geometry
```
(a,q/4+B_0,7q/4+B_0,q/4+B_0,e),
(a,q/4+B_0,3q/4+B_0,5q/4+B_0,e).
```
The half-span excess is `6B_0+2a+2e` at shift five; subtract a at shift four when e=a; add the bridge length after shift five. Multiple bridge sites can be forgotten without changing the minimum, by the [span and subdivision argument](https://github.com/eliottcassidy2000/math/blob/3c6d7f8330dd22ab77e2d6b66594184073de29da/research/gilbreath-all-separations-minimizer-count-and-bridge-subdivision.md). At most twelve named sites suffice. The common phase zero is a marked equality in the sense of the [endpoint-rank test](https://github.com/eliottcassidy2000/math/blob/8e76e8ef7c5b258482a862b30132800190bb597a/research/fermat-lonely-runner-shifted-crt-window-smith-and-endpoint-pins.md), not a parity agreement that can be independently assigned.

## Exact residue replay

For excess ≤39 each of a, B_0 and e is at most 19 from the excess formula and B_0≥a+1. In a fold of depth r≤4 every constant term after separating q/4 has absolute value ≤2^r·19; a comparison of two such affine expressions has constant term at most 608 in magnitude. Thus all absolute signs, ordering tests and valuation comparisons stabilize when q/4≥1024. The prime sieve depends on (q/4) mod 3,5,7,11, so an exponent period of 60 suffices. The output compresses to 12.

```js
const R=1024,cap=39,H=[18,33,30,39,18,33,36,30,18,35,30,30];
function T(x){let A=[x];while(x.length>1){x=x.slice(1).map((y,i)=>Math.abs(y-x[i]));A.push(x)}return A;}
function v(x){if(!x)return Infinity;let n=0;while(x%2===0){x/=2;n++;}return n;}
function drop(A){return A.findIndex((x,i)=>i>0&&x[0]<A[i-1][0]);}
const O=[];
function add(C,L){if(C>cap)return;let P=[[0,0]];for(const[u,v]of L){let[a,b]=P.at(-1);P.push([a+u,b+v]);}O.push([C,P]);}
for(let a=1; a<=cap; a++)for(let b=a+1;6*b+2*a<=cap;b++)for(let e=1;6*b+a+2*e<=cap;e++){
 const A=T([a,R+b,7*R+b,R+b,e]),B=T([a,R+b,3*R+b,5*R+b,e]);
 if(drop(A)!==4||drop(B)!==2||!A[4][0]||!B[2][0]||A.some((r,i)=>r.some((x,j)=>v(x)!==v(B[i][j]))))continue;
 const X=[[0,a],[1,b],[7,b],[1,b],[0,e]],Y=[[0,a],[1,b],[3,b],[5,b],[0,e]],C=6*b+2*a+2*e;
 for(const [L,M]of [[X,Y],[Y,X]]){
  if(e===a)add(C-a,[...L,...M.slice(1)]);
  add(C,[...L,...M]);
  for(let g=1;C+g<=cap;g++)add(C+g,[...L,[0,g],...M]);
 }
}
for(let s=12;s<72;s++){
 let best=Infinity;
 for(const[C,A]of O){
  if(C>=best)continue;
  if([3,5,7,11].some(p=>{let u=1;for(let j=0;j<s-2;j++)u=2*u%p;
   return p<=A.length&&new Set(A.map(([l,h])=>(l*u+h)%p)).size===p;}))continue;
  best=C;
 }
 if(best!==H[s%12])throw Error([s,best]);
}
```
