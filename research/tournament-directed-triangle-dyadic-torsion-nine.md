# Directed triangular marks first acquire 2-torsion at nine vertices

This strengthens the [six-vertex signed triangle obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/c92d9f166070d6f636ad9dd0ba3f3b5fd1bc9520/abstract-concepts/tournament-triangle-readouts-first-dyadic-torsion.md) when *every marked face must be an actual directed triangle in the same tournament*. The coefficient bank uses the signed triangle cycle rows on freely varying edge lifts. Only the face addresses come from the fixed tournament.

**Construction.** Start from the projective-plane face list in that note. Subdivide edges 12, 34 and 56 by inserting respective midpoints 7, 8 and 9 in both adjacent faces. Their pairs of opposite vertices are respectively 34, 56 and 12. Thus the new triangulation admits classes A={1,2,8}, B={3,4,9}, C={5,6,7}, and every face uses all three classes. Direct the cross-class arcs A→B→C→A, with any internal tournament in each class. Every one of these marked faces is a directed triangle:
```text
137 237 147 247 135 146 159 169 236 245 259 269 358 458 368 468
```
Subdivision preserves H_1=Z/2. Adding the remaining edges of the complete 1-skeleton cannot kill it: adding each edge without a new face contributes one free cycle. The face bank therefore has rank 16 over Q and rank 15 over F_2; on uniform mod 2^h edge lifts it reports 16h−1 bits. None of this imposes the same cyclic-orientation constraint on every possible edge-lift value.

**Minimality (finite exact replay).** For each tournament through eight vertices enumerate the binary nullspace of the entire directed triangle bank. If any subset had 2-primary rank loss, choose a Q-independent subset from it of full rational rank. Its binary dependence is one of the nonempty nullspace supports of the whole bank, and its marked rows are Q-independent. Conversely one such support suffices. Hence we test exactly the supports relevant to dyadic torsion, not just the rank of the whole bank. Each candidate has at most 20 rows (verified in the tournament enumeration) of squared norm 3. Every minor has absolute value at most 3^10=59049 by Hadamard's bound, which is less than the prime 65521; using that prime for rational rank is exact. Below six vertices the topological argument from the signed triangle note handles all subsets. No claim about odd torsion on six to eight vertices is made.

On six vertices the complete labeled run checks 240 supports; on seven it checks 107760. At eight the canonical extension enumerates 6880 tournament classes, checks 1566 nonempty nullspace supports and finds no witness. The canonical key orders vertices by outdegree, then minimizes the orientation code over equal-degree permutations; extending one representative by all outneighborhoods covers every next-size class by deleting the final vertex of a representative. This is a finite result and a construction, not a claim of global arithmetic descent.

## Replay (Node.js)
```js
function classes(m){
 let old=[0];
 for(let n=2;n<=m;n++){
   const newSet=new Set(),pair=Array.from({length:n},()=>new Int32Array(n)),pos=[];
   for(let j=1;j<n;j++)for(let i=0;i<j;i++){pair[i][j]=pos.length;pos.push([i,j]);}
   const len=(n-1)*(n-2)/2;
   for(const t of old)for(let mask=0;mask<1<<(n-1);mask++){
     const s=t|(mask<<len),deg=new Int8Array(n),a=Array.from({length:n},()=>new Int8Array(n));
     for(let h=0;h<pos.length;h++){const[i,j]=pos[h];if(s>>h&1){a[j][i]=1;deg[j]++;}else{a[i][j]=1;deg[i]++;}}
     const order=Array.from({length:n},(_,i)=>i).sort((i,j)=>deg[i]-deg[j]);const b=order.map(i=>deg[i]),used=new Uint8Array(n),seq=new Int8Array(n);let best=Infinity;
     function doCanon(h,v){if(h===n){best=Math.min(best,v);return;}for(const j of order){if(used[j]||deg[j]!==b[h])continue;
         let u=v;for(let k=0;k<h;k++)if(a[j][seq[k]])u|=1<<pair[k][h];if(u>=best)continue;used[j]=1;seq[h]=j;doCanon(h+1,u);used[j]=0;}}
     doCanon(0,0);newSet.add(best);
   }old=[...newSet]; 
 }
 const ij=[];for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)ij.push(j*(j-1)/2+i);return old.map(s=>ij.reduce((u,k,i)=>u|((s>>k&1)<<i),0));
}
function census(n,stopAtWitness=false,inputs=null){
 let E=[],e=Array.from({length:n},()=>[]);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){e[i][j]=E.length;E.push([i,j]);}
 let T=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
 let a=e[i][j],b=e[j][k],c=e[i][k];T.push({f:[i+1,j+1,k+1],a,b,c,u:(1<<a)|(1<<b)|(1<<c),p:(1<<a)|(1<<b),q:1<<c});}
 const bs=new Int32Array(E.length),cs=new Int32Array(E.length);const p=65521;
 function rank(rows,mask){let a=rows.filter((r,i)=>mask>>i&1).map(r=>{let v=new Int32Array(E.length);v[r.a]=v[r.b]=1;v[r.c]=p-1;return v;});let k=0;
 for(let i=0;i<E.length&&k<a.length;i++){let j=k;while(j<a.length&&a[j][i]===0)j++;if(j===a.length)continue;[a[k],a[j]]=[a[j],a[k]];let x=a[k][i];for(j=k+1;j<a.length;j++){let y=a[j][i];if(y)for(let z=i;z<E.length;z++)a[j][z]=(a[j][z]*x-a[k][z]*y+p*p)%p;}k++;}return k;}
 let maxT=0,dependent=0,checks=0,hits=0,first=null,firstSize=Infinity,counts={};
 for(const s of inputs||{*[Symbol.iterator](){for(let i=0;i<(1<<E.length);i++)yield i;}}){
   const rows=T.filter(t=>(s&t.u)===t.p||(s&t.u)===t.q);maxT=Math.max(maxT,rows.length);
   bs.fill(0);cs.fill(0);const ds=[];
   for(let i=0;i<rows.length;i++){let u=rows[i].u,v=1<<i;while(u){let j=31-Math.clz32(u);if(!bs[j]){bs[j]=u;cs[j]=v;break;}u^=bs[j];v^=cs[j];}if(!u)ds.push(v);}
   if(!ds.length)continue;dependent++;let got=false;
   for(let k=1;k<1<<ds.length;k++){let u=0;for(let j=0;j<ds.length;j++)if(k>>j&1)u^=ds[j];let l=0;for(let t=u;t;t&=t-1)l++;
     checks++;if(rank(rows,u)===l){got=true;counts[l]=(counts[l]||0)+1;if(l<firstSize){firstSize=l;first={s,reverse:E.filter((_,i)=>s>>i&1).map(([a,b])=>[a+1,b+1]),faces:rows.filter((_,i)=>u>>i&1).map(t=>t.f)};}}}
   hits+=got;if(got&&stopAtWitness)break;
 }
 return {n,maxT,dependent,checks,hits,first,counts};
}
for(const n of [6,7]) console.log(census(n));
const eight=classes(8);
console.log(eight.length,census(8,false,eight));
```
