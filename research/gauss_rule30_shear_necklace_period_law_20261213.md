# Why the strict shear has two different period counters

Use the [strict-shear functional graph and the time-eight walls](https://github.com/eliottcassidy2000/math/blob/287a33b96860d2db668c069be945417e357f157f/research/gauss_rule30_period8_bulk_walls_and_sheared_recurrence_20261213.md). This is ordinary Rule 30 in the right-moving frame, without a leading anchor. Let S mean the spatial shift (Sx)_j=x_(j+1).

Fix F^t(x)=S^k x, with t,k>0, and let r be the least spatial period of x. The relation commutes with S and F. It makes F invertible on the whole shear set, with inverse S^(−k) F^(t−1), and preserves r because F^t(x) still has spatial period r. Let a be the least number of F' s taking the *necklace* of x back to itself, so a divides t. Write F^a x=S^s x. Then

    (t/a)s = k (mod r),      least temporal period = a r/gcd(s,r).

Proof: F^t evaluated in steps of a gives the congruence. Any temporal return must first return the necklace, so time is a multiple of a; on those times it moves in shift steps s. The smallest such multiple is exactly the order stated. In particular k=1 forces gcd(t/a,r)=1 and gcd(s,r)=1, so the exact time period is ar. This law applies to any shift-commuting map in a sector with the indicated shear and finite spatial periods. The special Rule 30 geometry establishes finite r and enumerates the spatial necklaces through the deterministic width-(2t+k) compiler.

For k=1 the complete compiler counts through t=7 are below. Ignore the all-zero necklace in each row. Multiple instances of r mean distinct spatial necklaces; time periods are shown per necklace in the same order.

| t | Spatial necklace lengths | Corresponding exact time periods |
|---:|---|---|
| 1 | 2 | 2 |
| 2 | 4,4 | 8,8 |
| 3 | 2,5 | 2,5 |
| 4 | 29 | 29 |
| 5 | 2,38 | 2,38 |
| 6 | 46,46 | 92,92 |
| 7 | 2,12,51 | 2,12,51 |

In particular a full-line 46-site periodic background can have exact time period 92, despite the binary front’s power-of-two period law on finite anchored windows. The two length-46 necklaces cannot be fixed individually, since gcd(6,46)>1; they must be interchanged. Conversely the unique nonzero t=4 necklace makes a 29-cycle, not 116. These are spatially unanchored shears; the fixed center column is a different problem.

## Replay (Node)

```js
function run(t,k){
const W=2*t+k,N=1<<W, mask=N-1;
const next=new Uint32Array(N);for(let x=0;x<N;x++){let v=x,L=W;for(let u=0;u<t;u++){let z=0;for(let j=2;j<L;j++)z|=((v>>j&1)^((v>>(j-1)&1)|(v>>(j-2)&1)))<<(j-2);v=z;L-=2;}next[x]=(x>>1)|((v&1)<<(W-1));}
let V=new Uint8Array(N), res=[];for(let x=0;x<N;x++){if(V[x])continue;let y=x,L=new Map;while(!V[y]&&!L.has(y)){L.set(y,L.size);y=next[y];}if(L.has(y))res.push([...L.keys()].slice(L.get(y)).map(v=>v&1).join(""));for(let a of L.keys())V[a]=1;}
let result=[];for(let row of res){let a=row.split("").map(Number),v=a,tick=0;do{tick++;v=v.map((z,i)=>z^(v[(i+v.length-1)%v.length]|v[(i+v.length-2)%v.length]));}while(v.join("")!==row&&tick<=t*row.length);result.push([row,row.length,tick,v.join("")===row]);}return result;
}
for(const t of [1,2,3,4,5,6,7]) console.log(t,run(t,1));
```
