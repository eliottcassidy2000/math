# The fixed-determinant frontier at double-box rank

Use the [complete boundary slicing search](https://github.com/eliottcassidy2000/math/blob/77751d351827d280ae35fe79be9d53935e632fa58/research/folded-smith-double-box-rank-boundary-exact-slice-search.md) and the [signed exponent sum retained in the fault decoder](https://github.com/eliottcassidy2000/math/blob/b8601ec64356bfe0eaf13437dac0b7889a7dd6a7/research/folded-smith-fixed-determinant-fault-width.md). At the exact boundary rank 2r, the determinant changes both which shape wins and whether the ambient width improves.

| Axes | Best reduced rank <2r | Best ambient rank ≤2r | Exactly reduced rank 2r |
|---|---:|---:|---:|
| 2, 3, 5 | 25 | 24 | 24 |
| 2, 5, 7 | 49 | 48 | 48 |
| 3, 4, 5 | 42 | 41 | 41 |
| 3, 5, 7 | 64 | 64 | 71 |
| 2, 3, 5, 7 | 175 | 175 | 178 |
| 2, 3, 5, 11 | 272 | 269 | 269 |
| 3, 4, 5, 7 | 312 | 312 | 323 |

The four-axis bank **(2,3,5,11)** really improves at rank 16, from **272 to 269**. Its positive and negative exponent lists both sum to **2152**:
```
0,15,33,48,55,70,88,103,166,181,199,214,221,236,254,269
1,16,34,49,56,71,89,104,165,180,198,213,220,235,253,268
```
For **(2,3,5,7)**, the best exact rank-16 equal-sum width is **178**, not the unrestricted 175. Ambient rank 16 still attains 175 using a padded rank-14 witness. For (3,4,5,7), equality at the determinant raises the exact rank-16 width from 315 to 323 while ambient width 312 remains unchanged. Its exact boundary minimum is attained by a doubled box, so reduced rank is not the same as number of distinct support sites.

## The signed-height key and why the search is complete

Translate a common integer interval to [0,W] before converting to CRT slices; subtraction of a common integer leaves the signed exponent sum unchanged because both lists have the same rank. For each fixed slice label, compute the ordinary signed sum of the **integer lifts**, not just their CRT address. With three slices the forced third must fit both its support mask and the residual signed total. With four minimal slices, hash the first pair by its signed lower-dimensional tensor **and its signed lifted total**. Match it to a second pair with both keys negated. This avoids choosing a geometric cut that is shortest but has the wrong determinant. The weighted-sum constraint is checked after signed overlap cancellation and is linear, so it adds no extra shape case.

For rank strictly below the boundary only a unit box or three slices with at least two minimal ones are possible (the earlier gap proves this). Two minimal slices must cancel somewhere when added. This is the additional below-boundary filter in the replay. At equality use the three mass cases proved in the boundary note. Each search is over finite anchored width; the code verifies all packet folds and the integer determinant identity for its witness. The signed modulus is never used in place of that last check.

```js
function audit(){
function plan(m,strict,det,below){
 const d=m.length,P=m.reduce((a,b)=>a*b),J=m.map(x=>P/x),mu=1<<(d-1),bits=n=>1n<<BigInt(n);
 const sub=(n,k)=>{let out=[];function go(x,a){if(a.length===k){out.push(a);return;}for(let y=x;y<n;y++)go(y+1,[...a,y]);}go(0,[]);return out;};
 const cart=(sets,f,i=0,a=[])=>{if(i===sets.length){f(a);return;}for(let x of sets[i])cart(sets,f,i+1,[...a,x]);};
 const pcs=(p,n)=>[p,n,p|n];
 const pop=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
 const sum=(A,B,s)=>{let p=B[s?1:0],n=B[s?0:1],c=(A[0]&n)|(A[1]&p);return [(A[0]|p)&~c,(A[1]|n)&~c,A[0]&p,A[1]&n,pop(c)];};
 const sig=(a,s)=>[a[s?1:0],a[s?0:1],a[s?3:2],a[s?2:3]].map(t=>t.toString(16)).join(':');
 const axes=[];
 for(let axis=0;axis<d;axis++){
  const rest=m.map((x,i)=>i).filter(i=>i!==axis),size=P/m[axis];
  const index=a=>a.reduce((n,x,j)=>n*m[rest[j]]+x,0);
  const B=[],H=[],res=[];
  cart(rest.map(i=>Array.from({length:m[i]},(_,j)=>j)),a=>res.push(a.reduce((n,x,j)=>n+x*J[rest[j]],0)%P));
  const choose=(extra)=>{let pool=extra?H:B;
   cart(rest.map((i,j)=>sub(m[i],extra?.includes(j)?3:2)),sets=>{
    const get=(perm)=>{let p=0n,n=0n;
     cart(sets,a=>{let ix=sets.map((s,j)=>s.indexOf(a[j])),v=ix.reduce((x,y,j)=>x+(extra?.includes(j)?0:y),0);
      if(extra){let [i,j]=extra;if(ix[j]===perm[ix[i]])return;v+=+(ix[j]===perm[(ix[i]+1)%3]);}
      if(v%2)n|=bits(index(a));else p|=bits(index(a));
     });pool.push(pcs(p,n));};
    if(extra){for(const x of [0,1,2])for(const y of [0,1,2])if(x!==y)get([x,y,3-x-y]);}else get(null)
   });
  };choose(null);for(let i=0;i<rest.length;i++)for(let j=i+1;j<rest.length;j++)if(m[rest[i]]>=3&&m[rest[j]]>=3)choose([i,j]);
  axes.push({axis,B,H,res});
 }
 function check(W){
  for(let {axis,B,H,res} of axes){
   const q=m[axis],Z=Array(q).fill(0n);for(let i=0;i<q;i++)for(let j=0;j<res.length;j++)if((i*J[axis]+res[j])%P<=W)Z[i]|=bits(j);
   let A=Z.map(z=>B.filter(v=>(v[2]&~z)===0n)),E=Z.map(z=>H.filter(v=>(v[2]&~z)===0n));
   function tot(lab,X,sign){
 let z=0;for(let i=0;i<res.length;i++){
  const bit=bits(i),a=(X[0]&bit?1:0)+(X.length>=4&&(X[2]&bit)?1:0),b=(X[1]&bit?1:0)+(X.length>=4&&(X[3]&bit)?1:0);
  z+=(a-b)*((lab*J[axis]+res[i])%P);
 }return sign?-z:z;
}
const output=(why,lists)=>{
    let p=[],n=[];for(let [lab,X,sign] of lists)for(let i=0;i<res.length;i++){
     let a=(X[0]&bits(i)?1:0)+(X.length>=4&&(X[2]&bits(i))?1:0),b=(X[1]&bits(i)?1:0)+(X.length>=4&&(X[3]&bits(i))?1:0);
     while(a--) (sign?n:p).push((lab*J[axis]+res[i])%P);
     while(b--) (sign?p:n).push((lab*J[axis]+res[i])%P);
    }return {why,axis,p:p.sort((a,b)=>a-b),n:n.sort((a,b)=>a-b)};
   };
   for(let a=0;a<q;a++)for(let b=a+1;b<q;b++)for(let X of A[a])if((X[2]&~Z[b])===0n&&(!det||tot(a,X,0)+tot(b,X,1)===0))return output('box',strict?[[a,X,0],[b,X,1],[a,X,0],[b,X,1]]:[[a,X,0],[b,X,1]]);
   for(let a=0;a<q;a++)for(let b=0;b<q;b++)if(a!==b)
    for(let X of A[a])for(let Y of (below?(a<b?A[b]:[]):(a<b?A[b].concat(E[b]):E[b]))){
     let isH=pop(Y[2])>mu;
     for(let s of [0,1]){let V=sum(X,Y,s);if(below&&V[4]===0)continue;if(isH&&2*V[4]<mu)continue;if(strict&&(isH?2*V[4]!==mu:V[4]!==0))continue;
      const occ=V[0]|V[1];for(let c=0;c<q;c++)if(c!==a&&c!==b&&(occ&~Z[c])===0n&&(!det||tot(a,X,0)+tot(b,Y,s)+tot(c,V,1)===0))return output(isH?'one box and two hexagons':'two box slices',[[a,X,0],[b,Y,s],[c,V,1]]);
     }
    }
   if(!below)for(let a=0;a<q;a++)for(let b=a+1;b<q;b++){
    if(b>=q-2)continue;let M=new Map();
    for(let X of A[a])for(let Y of A[b])for(let s of [0,1])M.set(sig(sum(X,Y,s),0)+(det?'@'+(tot(a,X,0)+tot(b,Y,s)):''),[X,Y,s]);
    for(let c=b+1;c<q;c++)for(let e=c+1;e<q;e++)for(let X of A[c])for(let Y of A[e])for(let s of [0,1]){
     let V=sum(X,Y,s);
     for(let g of [0,1]){let hit=M.get(sig(V,1-g)+(det?'@'+(-tot(c,X,g)-tot(e,Y,s^g)):''));if(hit)return output('four box slices',[[a,hit[0],0],[b,hit[1],hit[2]],[c,X,g],[e,Y,s^g]]);}
    }
   }
  }return null;
 }
 let l=0,h=P-1;while(h-l>1){let w=(h+l)>>1;if(check(w))h=w;else l=w}
 let x=check(h);if(!x||x.p.length!==x.n.length||(strict?x.p.length!==2*mu:x.p.length>2*mu))throw Error(JSON.stringify(x));
 for(let a of m){const D=P/a,c=new Map();for(let e of x.p)c.set(e%D,(c.get(e%D)||0)+1);for(let e of x.n)c.set(e%D,(c.get(e%D)||0)-1);if([...c.values()].some(t=>t))throw Error("marginal");}
 return [m,h,x];
}
return [[2,3,5],[2,5,7],[3,4,5],[3,5,7],[2,3,5,7],[2,3,5,11],[3,4,5,7]].map(m=>{
 const [l,a,e]=[plan(m,false,true,true),plan(m,false,true,false),plan(m,true,true,false)];
 for(const u of [l,a,e])if(u[2].p.reduce((x,y)=>x+y,0)!==u[2].n.reduce((x,y)=>x+y,0))throw Error('det');
 return [m,l[1],a[1],e[1],e[2]];
});
}
console.log(audit());
```

For interpretation as one-step Smith data, the [common-field construction for prescribed equal-sum lists](https://github.com/eliottcassidy2000/math/blob/28d3cd796e5aa2ecb6a99b8ead6c998bf0359a8b/research/marked-smith-arbitrary-exponent-lists-common-number-field.md) supplies orders with the same mark. Equal signed exponent sum controls the norm/determinant, not the order discriminant unless a separate arrangement test succeeds. There is no claim these are the Smith data of the released Lean matrix.
