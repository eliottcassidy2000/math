# Exact two-defect Hamiltonian counts: crossed versus nested chords

Start with the transitive tournament on a linear order and reverse exactly two arcs on four distinct vertices a<c<b<d. Let x,y,z be the three gap sizes between those four positions (so the total span contains x+y+z+4 vertices). Exterior vertices outside the span do not change the count. For the **crossed** reversals b→a and d→c, the full Hamiltonian-path count is

    H_cross = 1 + 2^(x+y+1) + 2^(y+z+1)
                − 1_(z=0)2^x − 1_(x=0)2^z + 2^(x+z+1) 3^y.

For the **nested** reversals d→a and b→c, it is

    H_nest = 1_(y>0) + 2^(x+y+z+2) + 2^y − 2^(x+z+1)
                      + 2^(x+z+1) 3^y.

For separated reversed intervals the two counts simply multiply by the ordinal-sum factorization. This turns the old crossing/nesting distinction for backward tournament arcs into an exact integer family, not just a residue test. For example the crossed gap pattern (0,1,1) gives **23 full paths** on six vertices, hence reaches the 7 mod 8 prime lane without converse symmetry. These particular families do not cover all odd targets.

## Count the actual backward jumps

Every increasing run is forced by its assigned vertices. If both jumps are used, there are two possible jump orders. For either order, a vertex in either outer gap can occupy two runs and a vertex in the middle gap can occupy three. No prohibited forward arc remains within a run because the endpoints of each reversed arc lie in different runs. This gives the shared last term 2·2^(x+z)3^y.

For the crossed case, the path using neither jump is the original increasing order. Using only b→a gives two choices for each of x+y+1 interior vertices between a and b. The absent forward c→d inside the final run can spoil such a choice only if z=0 (otherwise a forced final-run vertex between b and d blocks adjacency). In that case c and d must be consecutive in that run, leaving 2^x spoiled choices. The reflection-reversed calculation gives the other one-jump term and its correction.

For the nested case, the increasing path exists iff the inner reversed arc is not between consecutive vertices, i.e. y>0. Using only the outer jump gives 2^(x+y+z+2) placements. The absent inner forward arc spoils a placement exactly when its two endpoints are in the same run with none of the y intervening vertices in that run. This removes 2 choices of run times 2^(x+z). Using only the inner jump gives 2^y paths, with the absent outer forward arc joining different runs and imposing no extra restriction.

## Replay

Direct Hamiltonian subset DP checks 210 crossed and nested boards. The formulas count full directed paths, not fixed paths under reflection.

```js
function hp(n,E){const N=1<<n,A=Array.from({length:n},(_,i)=>(N-1)^((1<<(i+1))-1));for(const [a,b] of E){A[a]^=1<<b;A[b]^=1<<a;}const d=new Uint32Array(N*n);for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;for(let s=1;s<N;s++)for(let i=0;i<n;i++){const c=d[s*n+i];if(c)for(let j=0;j<n;j++)if((A[i]&~s)>>j&1)d[(s|1<<j)*n+j]+=c;}let h=0;for(let i=0;i<n;i++)h+=d[(N-1)*n+i];return h;}
let checks=0;
for(let x=0;x<=4;x++)for(let y=0;y<=4;y++)for(let z=0;z<=4;z++){
 const a=0,c=x+1,b=c+y+1,d=b+z+1;
 if(d>=12)continue;
 const cross=1+2**(x+y+1)+2**(y+z+1)-(z===0?2**x:0)-(x===0?2**z:0)+2**(x+z+1)*3**y;
 const nest=(y>0?1:0)+2**(x+y+z+2)+2**y-2**(x+z+1)+2**(x+z+1)*3**y;
 let h1=hp(d+1,[[a,b],[c,d]]),h2=hp(d+1,[[a,d],[c,b]]);
 if(h1!==cross||h2!==nest)throw Error([x,y,z,h1,cross,h2,nest]);
 checks+=2;
}
console.log(checks);
```
