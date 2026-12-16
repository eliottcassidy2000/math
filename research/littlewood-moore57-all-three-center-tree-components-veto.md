# Moore-57: no tree component with exactly three internal vertices

In the balanced marking of a hypothetical Moore-57 graph, the mixed matching support cannot have a tree component with exactly three nonleaf vertices. The two outer groups have at least one leaf. The case of no middle leaves was [excluded analytically](https://github.com/eliottcassidy2000/math/blob/9886bb5ec50026633c529648e05c68e3fea3c3c1/research/littlewood-moore57-subdivided-double-star-cross-gram-veto.md). This covers **all positive middle-leaf counts**, including spanning components, by a finite exact integer screen. This is not a Moore-57 nonexistence proof.

## The six named blocks and how the search is exhausted

Let a–b–c be the three internal vertices. Let k,m,l be the numbers of their leaves at a,c,b respectively, so k≥m≥1 after reflection, l≥1 and k+m+l≤54. Use the basis of constant-on-group vectors in the order (left leaves, right leaves, b, a, c, middle leaves), with value one on each group rather than unit normalization. This is a weighted basis, with weights (k,m,1,1,1,l). The [diameter-four local carry](https://github.com/eliottcassidy2000/math/blob/89241c25558d1ffd8a0766f2a04982c2be070f48/research/heraclitus_moore57_spanning_tree_two_carries_and_spanning_double_star_veto.md) makes all mixed correlations 1/7,3/7,5/7 in the positive tree gauge. All leaf edges have the same value a₀/7, since opposite-parent leaf pairs have only two exceptional routes and these must cancel. Write b₀/7,d₀/7 for the center edges. Write t for the clean a–c sign, and u,v,w for the respective clean signs from left leaves to b, middle leaves to c, and left leaves to c. The opposite sign for each pair of leaf groups is forced by the same two-route cancellation.

Each sibling contrast lies in ker G. Each of the two three-dimensional blocks of G on the six groups is positive definite: on one side the left and right leaf sums leak to disjoint outer-center targets, and b has independent leakage to the middle leaves. On the other side a,c have independent leakage to their left and right leaves, and the middle leaf sum has nonzero leakage at b. Thus the six-dimensional space is in im G. Since A preserves ker G, the component block of A maps each group sum to a vector constant on each group. It follows that within-group signed row sums are integers of fixed parity, and each rectangle of clean signs has constant row and column sums with the same integer total.

The scan generates all such row and column margins subject to necessary tests only. The spectral interval [−8,7] of A gives each sibling sum a strict bound (its leaf-group vector has a nonzero center coordinate after applying A). For a cross rectangle with pair of row and column sums x,y, the normalized entry has square xy, so 4xy≤225 follows from the norm bound on 2A+I. The code uses the adjacent-center, own-parent and remote-outer-center route equations mod 7:
```
b₀+t d₀+(k−l)a₀u = 0
d₀+t b₀+(l−m)a₀v = 0
a₀(1+C_L)+u b₀ = 0
a₀(1+C_R)−v d₀ = 0
a₀(1+C_M)−u b₀+v d₀ = 0
a₀(t+x)+u d₀ = 0
a₀(t+y)−v b₀ = 0.
```
Here C_L,C_R,C_M are the sibling sums and x,y are the two margins between the outer leaf groups. Each identity sums exactly the direct and one-mixed routes; all external routes are clean. The margin screens leave 29,982 named quotient records, before imposing the cross-Gram system.

## The exact contradiction

The quotient of 49G is block diagonal; its diagonal and zero entries are fixed by the edge magnitudes. Five leakage pairings remain unknown. Each is integral after multiplying by 49: its two marked endpoints share exactly one neighbor in the mixed support, so all other route contributions have integer numerators over seven, and the direct product in the exceptional route has denominator 49. The matrix function in the replay gives the full shape in the weighted basis. The projected commutator of 7A and 49G is a linear system in these five unknown integers. We may project because the six-dimensional space reduces G. Only the upper entries of the commutator are needed because it is skew-adjoint for the same weights.

Every one of the 29,982 systems is inconsistent **already modulo 101**, and also modulo 103. In particular no PSD or uncertain floating-point rank threshold enters the last step. The middle-one-leaf stratum has 216 records, all inconsistent as well.

```js
const m7=x=>((x%7)+7)%7;
function sb(n,e,a){return Array.from({length:14},(_,i)=>i-7).filter(s=>Math.abs(s)<=n-1&&(s-(n-1))%2===0&&(n*(n-1-s))%4===0&&m7(a*(1+s)+e)===0);}
function rect(k,l){const r=[];for(let s=-k*l;s<=k*l;s+=2){if(s%k||s%l)continue;const a=s/k,b=s/l;if((a-l)%2||(b-k)%2||4*a*b>225)continue;r.push([a,b]);}return r;}
const P=101, mod=x=>((x%P)+P)%P;
const inv=Array(P).fill(0);for(let x=1;x<P;x++)for(let y=1;y<P;y++)if(x*y%P===1){inv[x]=y;break;}
function comm(A,G){const out=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){let v=0;for(let z=0;z<6;z++)v+=A[i][z]*G[z][j]-G[i][z]*A[z][j];out.push(v);}return out;}
function matrix(k,m,l,a,b,d,HL,HR,J,HLm,HRm,empty=false){
 const g=49-a*a,h=49-b*b,j=49-d*d;
 return [[empty?0:k*g,0,HL,0,0,0],[0,empty?0:m*g,HR,0,0,0],[k*HL,m*HR,empty?0:l*g+h+j,0,0,0],[0,0,0,empty?0:k*g+h,J,l*HLm],[0,0,0,J,empty?0:m*g+j,l*HRm],[0,0,0,HLm,HRm,empty?0:l*g]];
}
function solve(A,k,m,l,a,b,d,cache){
 const key=[k,m,l,a,b,d].join(',');
 let z=cache.get(key);
 if(!z){const zero=Array(5).fill(0),G=matrix(k,m,l,a,b,d,...zero);const units=zero.map((_,i)=>matrix(k,m,l,a,b,d,...zero.map((_,j)=>i===j?1:0),true));z={G,units};cache.set(key,z);}
 const cols=z.units.map(G=>comm(A,G)),rhs=comm(A,z.G).map(x=>-x);
 const M=rhs.map((v,i)=>cols.map(c=>mod(c[i])).concat(mod(v)));
 let rank=0;
 for(let j=0;j<5;j++){const w=M.findIndex((r,i)=>i>=rank&&r[j]);if(w<0)continue;
 [M[rank],M[w]]=[M[w],M[rank]];const r=M[rank],t=inv[r[j]];for(let i=j;i<=5;i++)r[i]=mod(r[i]*t);
 for(let i=0;i<M.length;i++)if(i!==rank&&M[i][j]){const s=M[i],t=s[j];for(let p=j;p<=5;p++)s[p]=mod(s[p]-t*r[p]);}
 rank++;
 }
 if(M.slice(rank).some(r=>r[5]))return ['none'];
 if(rank<5)return ['sing',rank];
 const x=M.slice(0,5).map(r=>r[5]>50?r[5]-101:r[5]);
 if(rhs.some((y,i)=>y!==cols.reduce((s,c,j)=>s+c[i]*x[j],0)))return ['notint'];
 const prod=[(49-a*a)*(49-b*b),(49-a*a)*(49-d*d),(49-b*b)*(49-d*d),(49-a*a)*(49-b*b),(49-a*a)*(49-d*d)];
 const terms=[a*b,a*d,b*d,a*b,a*d];
 if(x.some((y,i)=>y*y>prod[i]||(y+terms[i]-7)%14))return ['out'];
 return ['ok',x];
}
function scan(Llo,Lhi){
 const stats={},cand=[],cache=new Map,sz=new Map;
 const rec=(n,m)=>{const s=n+','+m;if(!sz.has(s))sz.set(s,rect(n,m));return sz.get(s)};
 for(let l=Llo;l<=Lhi;l++)for(let m=1;2*m+l<=54;m++)for(let k=m;k+m+l<=54;k++)
 for(const a of [1,3,5])for(const b of [1,3,5])for(const d of [1,3,5])for(const t of [-1,1])for(const u of [-1,1])for(const v of [-1,1]){
 if(m7(b+t*d+(k-l)*a*u)||m7(d+t*b+(l-m)*a*v))continue;
 const X=sb(k,u*b,a),Y=sb(m,-v*d,a),Z=sb(l,-u*b+v*d,a);
 if(!X.length||!Y.length||!Z.length)continue;
 for(const [x,y] of rec(k,m)){
 if(m7(a*(t+x)+u*d)||m7(a*(t+y)-v*b))continue;
 for(const [p,pp] of rec(k,l))for(const [s,ss] of rec(m,l))
 for(const w of [-1,1])for(const cx of X)for(const cy of Y)for(const cz of Z){
 const A=[[7*cx,7*x,7*u,a,7*w,7*p],[7*y,7*cy,-7*v,-7*w,a,7*s],[7*k*u,-7*m*v,0,b,d,l*a],[k*a,-7*m*w,b,0,7*t,-7*l*u],[7*k*w,m*a,d,7*t,0,7*l*v],[7*pp,7*ss,a,-7*u,7*v,7*cz]];
 const r=solve(A,k,m,l,a,b,d,cache);
 stats[r[0]]=(stats[r[0]]??0)+1;
 if(r[0]==='ok'||r[0]==='sing')cand.push([k,m,l,a,b,d,t,u,v,w,x,y,p,pp,s,ss,cx,cy,cz,r]);
 }
 }
 }
 return {stats,cand};
}
if(JSON.stringify(scan(1,52))!=='{"stats":{"none":29982},"cand":[]}')throw Error("full scan");
if(JSON.stringify(scan(1,1))!=='{"stats":{"none":216},"cand":[]}')throw Error("one middle leaf");
```
For the independent modular check, replace `P=101` by `P=103`; the scan exits at the inconsistency branch on every record, before reconstructing integer representatives. This proof does not address trees with four or more internal vertices.
