# The split multi-orbit clock achieves its exact budget with actual vertex reads

2026-12-11 · Hardy. The [closed split observer budget](hardy_nim_split_multiple_orbit_observer_closed_budget_20261211.md) is unchanged when sensors are restricted to actual sites, provided the reversible equivariant update can still be freely chosen. The sensor locations can be chosen before designing the update. This is a different scope from fixing the Heisenberg or native tournament taps.

Let \(P=C_E\times P'\) with \(E=\exp P\), let \(H\) be split abelian over \(K=\mathbf F_q\), and let \(m\) be the number of free orbits of \(P\times H\). Put \(L=|P'|\), \(B=I_m+\sum_{j\le m/2}I_j\), and \(h=\lceil |H|/B\rceil\). Pick **any** \(h\) distinct elements \(X\subset H\). In the first free orbit, place sensors at the sites indexed by
\[
                  \{1\}\times P'\times X .
\]
There is a reversible equivariant linear clock for which these \(Lh\) actual sensors recover the whole state.

## Partition the character columns for the given sensors

For \(S\subset\widehat H\), let \(r_X(S)\) be the rank of the evaluation submatrix \((\chi(x))_{x\in X,\chi\in S}\). The full character matrix over \(K\) is invertible, because \(q\) splits \(H\) and \(\operatorname{char}K\nmid |H|\). For the columns \(S\), choose a basis of \(|S|\) rows of the full matrix. Each translate \(aX\) has the same rank as \(X\): it just rescales columns by \(\chi(a)\). Its intersection with the chosen row basis is independent. Averaging that intersection size over all translations shows
\[
                       r_X(S)\ \ge\ h|S|/|H|.
\]
In particular \(|S|\le B r_X(S)\) for every \(S\). By [Edmonds's matroid partition theorem](https://nistdigitalarchives.contentdm.oclc.org/digital/collection/p16009coll6/id/88240/), the character columns partition into \(B\) sets each independently readable by the same actual sensor set \(X\). Assign each set to one of the \(B\) pairwise coprime degree-\(m\) time polynomials constructed in the budget theorem.

This replaces a globally full-spark requirement on site sensors. The Fourier matrix may have singular minors; it suffices that there is a partition into the independent groups which the temporal bins can separate.

## Make the first orbit cyclic in every assigned sector

On a character sector assigned polynomial \(f\), use the row update given by multiplication by \(t\) on
\[
        K[C_E][t]/(f(t)-z),\qquad z=g-1,
\]
where \(g\) generates \(C_E\), with the same update on each \(P'\) translate. Identify the \(m\) physical orbit coordinates over the group ring with \(1,t,\ldots,t^{m-1}\). The constant term of \(f(t)-z\) is a unit in the local ring \(K[C_E]\), making the clock invertible. Over \(K\) the row at \(1\in C_E\) in the first orbit is cyclic: \(z=f(t)\), so powers of \(t\) generate the group-ring coefficients and all orbit basis vectors. Its exact annihilator is \(f^E\), since \(z^E=0\) and the dimension is \(mE\). This includes \(E=1\) when \(P\) is trivial.

Invert the character transform to obtain a clock on the original sites. In each sector an actual site row \((1,p',x)\) projects to the cyclic row for \(p'\), with scalar \(\chi(x)\) (or the inverse-character convention, which gives the same argument). The pairwise coprime time polynomials separate the groups by polynomial projection in the update. Within a group, its submatrix on \(X\) is full column rank, so the projected sensor rows separate the cyclic seed rows. Iterating them spans every sector. These polynomial operations are performed on the time records; they do not require additional observations.

Thus the exact site-reader count is the previous linear lower bound \(Lh\). One sufficient horizon is \(mE\) times the number of occupied groups, from the common time annihilator; this is not asserted optimal in general. The result imposes **no** support or locality constraint on the update.

## Exact checks over \(\mathbf F_4\)

The replay checks that all 84 triples of sites of \(H=C_3^2\) can separate a partition into three character groups, the \(m=1\) case. It also checks a literal rank-18 time observability matrix for one site with \(m=2\). That example has 18 states over \(K\), so 18 ticks are optimal for its single reader.

```js

function mul(a,b){
 let r=0;for(;b;b>>=1){if(b&1)r^=a;a<<=1;if(a&4)a^=7;}return r;
}
function rank(M){
 const A=M.map(x=>x.slice());let k=0;
 for(let i=0;i<A[0].length&&k<A.length;i++){
  let j=k;while(j<A.length&&!A[j][i])j++;
  if(j===A.length)continue;
  [A[k],A[j]]=[A[j],A[k]];
  const inv=mul(A[k][i],A[k][i]);A[k]=A[k].map(x=>mul(inv,x));
  for(let j=k+1;j<A.length;j++){
   const u=A[j][i];if(u)for(let a=i;a<A[0].length;a++)A[j][a]^=mul(u,A[k][a]);
  }
  k++;
 }
 return k;
}
const pow=[1,2,3],D=Array.from({length:9},(_,i)=>[Math.floor(i/3),i%3]);
const ev=(x,c)=>pow[(x[0]*c[0]+x[1]*c[1])%3];
let sensors=0;
for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)for(let c=b+1;c<9;c++){
 const S=[a,b,c],good=[];
 for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)for(let k=j+1;k<9;k++){
   if(rank(S.map(x=>[i,j,k].map(y=>ev(D[x],D[y]))))===3)
     good.push((1<<i)|(1<<j)|(1<<k));
 }
 const go=u=>!u || good.some(v=>(v&u)===v&&(v&(u&-u))&&go(u^v));
 if(!go(511))throw Error("physical partition");sensors++;
}
if(sensors!==84)throw Error("sensor count");
const f=pow.map(a=>[mul(a,a),0]); // squares of the three nonzero linears
for(const u of pow)for(let v=0;v<4;v++){
 if([0,1,2,3].every(t=>(mul(t,t)^mul(v,t)^u)!==0))f.push([u,v]);
}
if(f.length!==9)throw Error("time polynomials");
let w=f.map(()=>[1,0]),rows=[];
for(let k=0;k<18;k++){
 rows.push(w.flat());
 w=w.map(([a,b],i)=>[mul(b,f[i][0]),a^mul(b,f[i][1])]);
}
if(rank(rows)!==18)throw Error("one-site time rank");

```

The point of the construction is that the sensor geometry enters as a character matroid, whereas the companion clock geometry enters as coprime time polynomials. Exact co-design is possible even when neither piece alone would have a uniform invertible-minor guarantee.
