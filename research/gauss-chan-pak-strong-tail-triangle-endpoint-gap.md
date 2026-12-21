# A terminal triangle repairs 168,149 one-apex misses at width 2^20

Start with a transitive chain and a single apex a, with binary word b recording the chain vertices beaten by a. After the chain place a directed triangle C, orienting every chain vertex toward every vertex of C. Let a beat exactly s vertices of C. Write B for the binary integer encoded most-significant-bit first, ε for its last bit, and H(b) for the original one-apex Hamilton-path count. The exact new count is
```
H_s(b) = 3H(b) + 3(3−s)B + (3−s)ε + 2[0<s<3].
```
If b starts with 1 and s<3, the resulting tournament is strong: every chain vertex reaches C, C can reach a, and a reaches the first chain vertex. Deleting a and any one triangle vertex leaves a transitive tournament. Thus this is a literal two-apex construction, not an ordered join.

This uses the finite [one-apex endpoint-gap classification](https://github.com/eliottcassidy2000/math/blob/521894a110ccb23a0da515ef348b7c907b387a1b/research/chan-pak-all-one-apex-width-gap-complete-census.md) and complements [Euler's particular two-apex product hits](https://github.com/eliottcassidy2000/math/blob/70e644a2c4fe7dcaa0c0706007c44c3575c05085/research/euler-chan-pak-two-apex-product-gap-hits.md). The old [general two-apex transfer](https://github.com/eliottcassidy2000/math/blob/67eb9dd69d99dae9c446c49ab43b2b822af998fc/05-knowledge/results/session216_overnight_constructions_20261107/two-apex-advances/ADVANCES.md) already counts these words, but its general scan is exponential in the chain width. Here the three-state terminal module collapses to a binary cut register that permits a complete near-gap census of this restricted strong family.

## Path splitting gives the formula

Split a Hamilton path at a. In each run early chain vertices must precede triangle vertices. If the after-run has any chain vertices, its first chain vertex must be beaten by a. The number of assignments satisfying this requirement alone is B: the smallest chain vertex chosen after a has its corresponding bit set and all later chain vertices can be assigned independently. If there are no chain vertices after a, the all-before assignment of the bare one-apex tournament contributes E=1−ε, assuming b is nonempty.

If no triangle vertex is before a, assigning all three triangle vertices after gives 3(H(b)−E)+sE. If the before-run has any triangle vertex, its last vertex must beat a. For each of the three allowed before-run lengths and each of the 3−s possible terminal triangle vertices, both internal triangle paths are determined; this contributes 3(3−s)B when the after-run has chain vertices. If the after-run has no chain vertices, the full before-triangle contributes 3−s. For either partial before-length, the after-triangle starts at the cyclic successor of the before-terminal, and that successor must be beaten by a. There is exactly one such transition when 0<s<3 and none otherwise. Adding yields the formula. Direct independent subset Hamilton-path DP checked all 1,016 words of positive width at most seven and all four values of s.

The special case s=1 reads 3(H+2B)+2+2ε. It is not just the bare terminal-zero operation: one terminal zero adds B+ε to H, and two add 3B+ε. The s=1 triangle interpolates exactly between the two.

## Complete census for the named family

Let N=2^r, r≥5. The one-apex endpoint gap in H-coordinates is (2N²+3N+1,2N²+9N/2+1). Strip a possible leading zero run, since those vertices are universal sources. For a remaining word of width m the bounds B≥2^(m−1), B<2^m and H(b)<2^m force the following widths whenever s<3 and the count lies in the gap:
```
s=0: m=2r−2
s=1: m=2r−2 or 2r−1
s=2: m=2r−1 or 2r.
```
The s=3 case is simply 3H and not included in the strong family. Split b into prefix x of length a=floor(m/2) and suffix y of length b'=ceil(m/2). Let Z reverse the b' suffix bits and complement them. The one-apex inversion formula gives
```
H(xy)=H(x)+H(y)−1 + x Z(y) + [last(x)=1,first(y)=0].
```
The last term is the single adjacent cross-pair correction. Also H(2u)=H(u)+u+(u mod 2) and H(2u+1)=H(u), with H(0)=1. Consequently, as x increases by one, H(x) drops by at most 2^(a−1): at even x this is immediate from the recurrence; at a nonempty trailing run of ones, the successor has the same high prefix incremented and a run of zeros, whose added weight more than pays for the one local downward step. Since the linear coefficient of x inside H_s/3 is Z(y)+(3−s)2^b', each step in H_s is at least 3(2^(a−1)−1). For fixed y there are O(1) hits in the gap, found by binary search and a short scan. Total O(N log N), with no assumption on tournament counts outside this family.

At r=20 the census gives:
```
neither family:                   224768
one-apex only:                    224975
strong terminal-triangle only:    168149
both:                             168539
```
Thus the union covers 561,663 of the 786,431 interior values (71.4%). Each of the 168,149 new values is represented by a strong tournament with feedback-vertex number exactly two, since the independent one-apex chart rules out one. The triangle chart itself has 724,622 parameter triples; duplicates in this number are not additional distinct counts. One example has Q=N²+2273523, s=0, width 38 and split x=430186, y=3 (both shores length 19); its Hamilton count is 2,199,027,802,599. The observed union coverage is not an asymptotic assertion and leaves 224,768 values open even at this scale.

```js
function stats(r){
 const N=2**r,M=N/2,L=3*N/2,U=9*N/4,base=2*N*N+1;
 const H=new Float64Array(N),J=new Float64Array(M),R=new Uint32Array(M),one=new Uint8Array(U-L-1),two=one.slice();
 H[0]=1;for(let x=1;x<N;x++){let u=x>>1;H[x]=H[u]+((x&1)?0:u+(u&1));if(x<M){R[x]=R[u]/2+(x&1)*M/2;J[x]=J[u]+(x&1)*Math.ceil(u/2);}}
 for(let y=0;y<M;y++)for(let z=0;z<=1;z++){
  let f=x=>N*(x-y)-R[x]+R[y]-x*y-J[x]-J[y]-z*(Math.ceil(x/2)+Math.ceil(y/2));
  let a=0,b=M;while(a<b){let h=(a+b)>>1;if(f(h)<=L)a=h+1;else b=h}
  for(let x=a;x<M;x++){let v=f(x);if(v>=U)break;one[v-L-1]=1}
 }
 let samples=0,fixture=[];
 for(let s=0;s<3;s++)for(const m of [[2*r-2],[2*r-2,2*r-1],[2*r-1,2*r]][s]){
  const a=Math.floor(m/2),b=m-a,A=2**a,B=2**b,Z=new Uint32Array(B);
  for(let y=1;y<B;y++)Z[y]=Z[y>>1]/2+(y&1)*B/2;
  for(let y=0;y<B;y++){
   const z=B-1-Z[y],g=z+(3-s)*B,c=H[y]-1+(3-s)*y,first=y>=B/2?0:1,e=y&1;
   const f=x=>3*(H[x]+g*x+c+(first&&(x&1)))+2*(s>0)+(3-s)*e;
   let lo=A/2,hi=A;while(lo<hi){let x=(lo+hi)>>1;if(f(x)<=base+2*L)lo=x+1;else hi=x;}
   for(let x=lo;x<A;x++){const v=(f(x)-base)/2;if(v>=U)break;two[v-L-1]=1;samples++;if(fixture.length<4&&!one[v-L-1])fixture.push([v,s,m,x,y]);}
  }
 }
 let c=[0,0,0,0],by=Array.from({length:3},()=>[0,0,0,0]),longest=0,k=0;
 for(let i=0;i<one.length;i++){let j=one[i]+2*two[i];c[j]++;by[(L+i+1)%3][j]++;if(j){longest=Math.max(k,longest);k=0}else k++;}
 return {r,c,by,longest:Math.max(k,longest),samples,fixture};
}
for(let r=12;r<=20;r++)console.log(stats(r));
```
