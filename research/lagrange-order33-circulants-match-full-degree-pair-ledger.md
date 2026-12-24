# The order-33 circulant collision after the full degree-pair read

The stronger question after the [order-15 example](https://github.com/eliottcassidy2000/each-problem/commit/1dd222489d040f30a5520fa6ccafc3bc259a5153) has a positive answer. On Z/33 take the forward-difference sets

    S = {1,2,3,4,5,6,10,11,12,13,14,15,16,24,25,26}
    T = {2,3,4,11,12,13,14,15,16,23,24,25,26,27,28,32}.

Both have 1,496 directed triangles. For each unordered pair of overlap degrees and each exact size r=0,1,2 of physical intersection, the counts of unordered distinct triangle pairs agree. The intersection-size totals are (834988,263604,19668). The degree histogram is
375:396, 376:198, 377:132, 378:132, 379:198, 380:66, 381:264, 393:110
(using a loop-free intersection graph; add one for its reflexive row read).
Nevertheless the overlap graphs have 16,168,328 versus 16,168,262 triangles. Since the number of centered wedges is fixed by the degree histogram, the first three-triangle contribution to the ninth trace differs by **594**, with T larger. In particular the boards cannot be isomorphic. This concerns the three-triangle correction, not equality of any other terms in the ninth trace.

## Why the full pair register has a small Gram implementation

For each overlap degree d and each undirected physical edge e let C_e(d) count directed triangles of degree d containing e. In a vertex-transitive tournament let N_d be the number of triangles of degree d, and h_d=3N_d/n the common count through a vertex. Work with ordered pairs, legal to repeat. For each pair of degrees d,f the first and second binomial intersection moments are

    M1(d,f) = n h_d h_f,
    M2(d,f) = sum_e C_e(d) C_e(f).

The third moment is the diagonal N_d (only repeated triangles), and the zeroth is N_d N_f. Hence exact bin counts are recovered by binomial inversion. In particular after row degrees are fixed, the *aggregate degree-pair overlap count* already determines the exact intersection-size bins, because R_1+R_2+R_3=M1−M2+M3. The new information is precisely an edge-incidence Gram matrix, not all the edge names. The formula also proves why a scan for the aggregate degree-pair overlap is enough.

For a circulant on odd n every physical edge has distance j in 1,…,(n−1)/2; all n edges at that distance give equal C_e. One can therefore build the entire Gram matrix from triangles through vertex 0: tally each such triangle once at each of the two incident edges and divide by two after pooling signs of the same distance. Even without that compression, the exact replay below enumerates one representative of each unit orbit and finds no separator at any smaller odd order. This agrees with [Cauchy's independent scan through 31](https://github.com/eliottcassidy2000/each-problem/commit/38deb1a92df8fecbeddf090a401fd7453d0081cf).

Historical lenses: [complement-support overlap weight](https://github.com/eliottcassidy2000/math/commit/87533b9f8edbe2255f31a001ef9856b1eb6af4b0), [Sigma's hidden simplex statistic](https://github.com/eliottcassidy2000/math/commit/b008077496de00639004bad5fdc31b2d822586f5), and [the shifted independence basis](https://github.com/eliottcassidy2000/math/commit/a1726ae866e7a4cd0ab333cd6e79ba5476029d64). The distinction here is between second-order edge-completion Gram data and closure in the actual intersection graph. It is analogous to, but not implied by, [the earlier two-endpoint marginal obstruction for path homology](https://github.com/eliottcassidy2000/each-problem/commit/2ebad36ca900e892704bf4b1469baec017c4f8da).

```javascript
// The following compact replay prints the unit-orbit scan and the first witness.
(()=>{
let rr=[],gcd=(a,b)=>b?gcd(b,a%b):a;
for(let n=3;n<=33;n+=2){const m=(n-1)/2,units=Array.from({length:n-2},(_,j)=>j+2).filter(u=>gcd(u,n)===1);let reps=0;
const tables=units.map(u=>Array.from({length:m},(_,j)=>{const v=u*(j+1)%n;return [1<<(Math.min(v,n-v)-1),v>m]}));
const groups=new Map();for(let mask=0;mask<1<<m;mask++){let ok=true;for(const t of tables){let r=0;for(let j=0;j<m;j++)if(((mask>>j&1)!==0)!==t[j][1])r|=t[j][0];if(r<mask){ok=false;break;}}if(!ok)continue;reps++;
let arc=new Int8Array(n),dt=new Int16Array(n),T=[];for(let j=1;j<=m;j++)arc[mask>>(j-1)&1?n-j:j]=1;
for(let d=1;d<=m;d++)for(let k=1;k<n;k++)if(k!==d&&arc[d]===arc[(k-d+n)%n]&&arc[d]===arc[n-k])dt[d]++;
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if(arc[j-i]===arc[k-j]&&arc[j-i]===arc[n+i-k])T.push([i,j,k,dt[Math.min(j-i,n-j+i)]+dt[Math.min(k-i,n-k+i)]+dt[Math.min(k-j,n-k+j)]]);
const deg=T.map(a=>a[3]).sort((a,b)=>a-b), key=T.length+"|"+deg.join();const group=groups.get(key);if(group)group.push({mask,T});else groups.set(key,[{mask,T}]);}
let finalists=0,mixTies=0;
for(const g of groups.values())if(g.length>1){finalists+=g.length;let mixes=new Map();for(const z of g){let H=new Map();let T=z.T;const c=T.length,b=Math.ceil(c/32),M=new Uint32Array(c*b); for(let i=0;i<c;i++)for(let j=0;j<i;j++){const [a,b1,c1,r]=T[i],[d,e,f,s]=T[j];if(a===d||a===e||a===f||b1===d||b1===e||b1===f||c1===d||c1===e||c1===f){M[i*b+(j>>5)]|=1<<(j&31);let k=1000*Math.min(r,s)+Math.max(r,s);H.set(k,(H.get(k)||0)+1);}}const km=[...H].sort((a,b)=>a[0]-b[0]).join();
const pc=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24};let K=0;for(let i=0;i<c;i++)for(let j=0;j<i;j++)if(M[i*b+(j>>5)]>>>(j&31)&1)for(let l=0;l<=(j>>5);l++)K+=pc(M[i*b+l]&M[j*b+l]);
if(mixes.has(km)){mixTies++;const p=mixes.get(km);if(p.K!==K)return {rr,n,a:p,b:{mask:z.mask,K},T:c,mix:km};}
else mixes.set(km,{mask:z.mask,K});
}}
rr.push({n,reps,finalists,mixTies});console.log(rr.at(-1));}
return {rr};
})();
```
