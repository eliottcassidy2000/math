# Arbitrary nonuniform two-port contacts cannot create new +2 centers on the 9272 founder

This answers the specific question after [the two-port collapse](https://github.com/eliottcassidy2000/each-problem/commit/afff2e5c21ff8f419eb573b53332cd553900b343). It is an all-size obstruction, including arbitrary nonuniform inter-block arcs and even nontransitive internal boards, **for these two fixed old contact types on this founder**.

Take the strong ten-site pair from that source: eight-site masks 17965208,84459684 (B named permutation 0,1,2,3,5,4,7,6); append old-to-new masks 2:2,311:399. Use old-to-new contact masks 2 for every new vertex of type X and 258 for every new vertex of type Y. Let F be an arbitrary tournament on the new vertices, each typed X or Y (both present). Use exactly F and these types on both founders. The reflection Q extended by identity on F still proves full spectrum and named tower equality. Both new contact types are mixed, preserving strength.

**Theorem.** If the enlarged Hamilton counts differ in absolute value by two, F must be transitive and its unique directed Hamilton order must place every X before every Y. Thus the old stock 9272·2^|F|−1851/+2 is the only result. Arbitrary nonuniform contacts within this fixed two-type alphabet do not produce any new +2 centers.

## Named run skeleton difference

Partition a full Hamilton path into maximal nonempty F-runs. At most three runs can occur: any noninitial F-run is entered from one of the two old vertices 1,8. Each run carries exactly two bits, the types of its first and last vertices. For an ordered list of endpoint signatures s, let N_A(s),N_B(s) count old-label skeletons with those distinct run tokens in order; adjacent run tokens are forbidden (maximality). For all 4+16+64 signatures up to three runs, the exact differences N_B−N_A are zero except:

one run: XX→2, YY→2, YX→4;
two runs: (XX,YX),(XX,YY),(YX,YX),(YX,YY) each →2.

This is a finite exact stock certificate; the replay below computes it independently from named old edges. Every three-run difference vanishes. It does not assume F is transitive, nor that a run contains only one type.

Let H_st(F) count Hamilton paths of F starting at type s and ending at t. Let C_XY(F) count ordered two-path covers of F with first path ending X, second path starting Y, irrespective of the two outside endpoint types. Then the stock identity is

    ΔH/2 = H_XX+H_YY+2H_YX+C_XY
          = H(F)+H_YX−H_XY+C_XY.

For a Hamilton path, the number of XY transitions minus YX transitions equals 1_(start X,end Y)−1_(start Y,end X). In C_XY, the concatenable covers correspond bijectively to individual XY steps marked in full Hamilton paths. All other covers have the opposite arc between the two cut endpoints. Thus the exact positive form is

    ΔH/2 = H(F) + total number of marked Y→X transitions on Hamilton paths of F
                  + number of NONCONCATENABLE ordered XY two-path covers of F.

All three summands are nonnegative. Equality ΔH=2 requires H(F)=1, which by the directed odd-cycle packing identity requires F transitive (a directed triangle already contributes at least two). Its unique Hamilton order can have no adjacent Y→X transition, hence all X precede Y. Conversely in this ordered transitive case there are no YX arcs and no nonconcatenable XY covers, so ΔH=2. The count itself is then exactly the source's collapsed two-block law.

No conclusion for a third contact type, distinct F on the two sides, or another founder.

## Reproducible exact certificate

The values fit within the exact integer range of JS numbers (at most 13! skeletons, and computed coefficients much smaller). DP index is (number of ordered run tokens used, used old mask, last old name or run-token sentinel). An appended run is allowed only after an entry old vertex; the next old vertex must be accessible from the ending type.

```js
function bd(m,n=8){let a=new Int32Array(n),k=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k++)
  if(m>>k&1)a[i]|=1<<j;else a[j]|=1<<i;return [...a]}
function rename(a,p){return p.map(i=>p.reduce((v,j,k)=>v|(((a[i]>>j)&1)<<k),0))}
function ext(a,m){let n=a.length;return a.map((v,i)=>v|(((m>>i)&1)<<n)).concat(((1<<n)-1)^m)}
let A=bd(17965208),B=rename(bd(84459684),[0,1,2,3,5,4,7,6]);
for(let [x,y] of [[2,2],[311,399]]){A=ext(A,x);B=ext(B,y)}
function stock(a,sig){
 let n=a.length,k=sig.length,N=1<<n,D=new Float64Array((k+1)*N*(n+1)),
 ix=(i,m,last)=>(i*N+m)*(n+1)+last;
 for(let v=0;v<n;v++)D[ix(0,1<<v,v)]=1;D[ix(1,0,n)]=1;
 let msk=[2,258];
 for(let i=0;i<=k;i++)for(let m=0;m<N;m++)for(let l=0;l<=n;l++){
  let v=D[ix(i,m,l)];if(!v)continue;
  let out=l===n?((N-1)^msk[sig[i-1]&1]):a[l];
  for(let s=out&~m;s;){let t=s&-s;s-=t;D[ix(i,m|t,31-Math.clz32(t))]+=v}
  if(l<n&&i<k&&msk[sig[i]>>1]>>l&1)D[ix(i+1,m,n)]+=v;
 }
 let total=0;for(let v=0;v<=n;v++)total+=D[ix(k,N-1,v)];return total
}
for(let k=1;k<=3;k++)for(let mask=0;mask<4**k;mask++){
 let sig=Array.from({length:k},(_,i)=>(mask>>(2*i))&3);
 let g=stock(B,sig)-stock(A,sig);
 let want=k===1?[2,0,4,2][sig[0]]:k===2&&!(sig[0]&1)&&(sig[1]&2)?2:0;
 if(g!==want)throw Error('stock difference');
}
```

Independent direct subset-Hamilton replay checked all 168 cross matrices for (b,c)=(1,2),(2,1),(1,3),(3,1),(2,2),(2,3),(3,2) with each block transitive; every +2 hit was exactly all X→Y. The symbolic run certificate covers every size and all F, not only the checked grid.

Three source mechanisms: [failed insertion bridge term](https://github.com/eliottcassidy2000/math/commit/88e1068e6dc80c0c5ba214a9697d1b2e4b4741fe), [squarefree endpoint reciprocity](https://github.com/eliottcassidy2000/math/blob/911b8381ed2a99d4ae213234ba5813d5d205fdaf/session197/path-polynomials/ENDPOINT_RECIPROCITY.md), [three-cover cyclic gate](https://github.com/eliottcassidy2000/math/blob/911b8381ed2a99d4ae213234ba5813d5d205fdaf/session197/path-polynomials/THREE_COVER_CYCLIC_GATE.md). The decisive step is keeping the typed maximal run endpoints, then subtracting marked actual XY arcs from the ordered two-cover stock. This is a literal positivity obstruction, not a general Chan–Pak conclusion.
