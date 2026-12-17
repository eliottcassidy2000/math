# Full reversal–height frontier for the three marked cyclic-13 supports

The [one-reversal phase threshold](https://github.com/eliottcassidy2000/math/blob/9f1c1301f94b6eaec4498d06fdb6363a111b6c04/research/cyclic-thirteen-theta-one-reversal-phase-threshold.md) prices the first two sign concessions. For the same three named 16-edge supports, this completes the optimization for every reversal budget at the **first** 13-adic digit and each ternary depth a≥8. All supports retain exact zero scores and the specified ternary continuation.

Each table entry is `budget:support:u,v` and represents height (u·3^a+v)/40. Support labels 0,1,2 mean 4+2, 5+1 and 6+0. At an omitted budget the optimum is unchanged. The support column names a realizing support, not all ties.

    0: 0:1:180,-140
    1: 0:1:60,-140
    2: 0:1:710,-110 ; 1:1:540,-140 ; 2:1:350,10 ; 4:2:320,280
    3: 0:1:410,-110 ; 3:0:408,-56 ; 4:2:400,160 ; 6:0:288,-16
    4: 0:1:830,-110 ; 1:1:656,-56 ; 2:1:425,-65 ; 4:1:424,16 ; 5:1:405,-5 ; 6:0:384,136 ; 7:1:250,-10
    5: 0:1:912,-56 ; 1:1:540,-140 ; 4:0:424,-32 ; 6:2:328,-104 ; 7:0:240,-560
    6: 0:1:824,-56 ; 1:1:336,16 ; 5:1:276,-4
    7: 0:1:448,-56 ; 3:1:184,32
    8: 0:1:710,-110 ; 1:1:540,-140 ; 2:1:496,-56 ; 4:2:480,320 ; 5:1:408,32 ; 6:2:320,280 ; 7:0:296,104
    9: 0:1:512,-56 ; 3:1:410,-110 ; 4:2:400,160 ; 5:0:360,-320 ; 6:0:272,104
    10: 0:1:830,-110 ; 1:1:425,-65 ; 3:1:405,-5 ; 4:0:384,-176 ; 5:1:344,-56 ; 7:2:304,-16
    11: 0:1:540,-140 ; 3:0:432,-104 ; 4:0:288,-56

The unrestricted minimum can always be reached by seven reversals, and seven are necessary in phases **4, 5, 8, 10**. Phase 11 is a clean non-convex tradeoff: no benefit from either one or two reversals, then the leading numerator falls **540 → 432 → 288** with three and four reversals. At phase 4 the fourth reversal improves the leading numerator by just one (425 → 424), whereas the seventh improves it by 134 (384 → 250). Thus the value of a reversal is neither constant nor subject to diminishing returns. These are marked-support results, not minima over all 16-edge supports.

## Proof and replay

From the [unique ternary-digit lifting law](https://github.com/eliottcassidy2000/math/blob/5f1a50beae2bd05dfc0ca1f56168f54db3edec62/research/cyclic-thirteen-theta-exact-eventual-affine-height-law.md), in the original arrow directions an edited entry is (d+n_e+3^a y_e)/d. Here d=10,40,5 for the three supports; y is an integer circulation, and y_e≡−(3^a)⁻¹ n_e mod 13d. This residue depends only on a mod 12. For a≥8 the sign is that of y_e if nonzero, and otherwise that of d+n_e. No zero-sign ambiguity occurs on the named support. With the common denominator 40, all candidates are ordered first by max |40y_e/d| and then by the largest signed offset on edges attaining that magnitude. Indeed 3^a>2 max |40(d+n_e)/d| on all three supports.

The signed optimum on 5+1 already has leading numerator at most 912 in every phase, by the [zero-reversal law](https://github.com/eliottcassidy2000/math/blob/dc85d8019a7934543d52611bb7179e678c1033d1/research/cyclic-thirteen-theta-zero-reversal-affine-height.md), so truncating to |y_e|≤23d (common leading numerator 920) discards no contender for any budget. Enumerate only the cotree flows. Each tree flow is then forced by divergence across its fundamental cut, so the procedure counts every possible circulation exactly once. Check the forced tree values against their intervals and fixed residues and keep each new strict improvement.

```js
const data=[[[4,0,-6],[0,9,-12],[10,0,-60],[0,11,-54],[1,4,-24],[6,1,-15],[1,9,-27],[11,1,-36],[2,5,90],[2,10,-150],[2,11,60],[4,11,-18],[10,5,-90],[12,6,-15],[11,9,24],[9,12,-15]],[[4,0,-60],[0,8,-135],[0,9,-30],[10,0,-105],[1,4,-24],[6,1,-24],[8,2,-180],[2,10,-60],[2,11,-120],[6,4,-72],[4,12,-36],[12,6,-96],[12,8,-45],[11,9,-120],[9,12,-150],[12,10,-45]],[[2,0,-90],[4,0,15],[0,9,30],[10,0,105],[3,1,-9],[1,4,-12],[6,1,-3],[2,9,-45],[2,10,150],[2,11,-15],[3,6,9],[6,4,-18],[10,4,45],[12,6,-30],[11,9,-15],[9,12,-30]]];
const B=data.map((E,s)=>E.map(([i,j,n])=>({i,j,sign:1,w:n+'/'+[10,40,5][s]})));
function allCosts(B) {
 const out=[], mod=(x,q)=>(x%q+q)%q;
 for(const [s,E] of B.entries()){
  const D=[10,40,5][s], M=13*D, H=23*D;
  const n=E.map(({sign,w})=>{let [a,b=1]=w.split('/').map(Number);return D*sign*a/b});
  const parent=Array.from({length:13},(_,i)=>i),root=i=>parent[i]===i?i:root(parent[i]);
  const tree=[],free=[];
  for(const [k,{i,j}] of E.entries())if(root(i)===root(j))free.push(k);else{parent[root(i)]=root(j);tree.push(k);}
  const adj=Array.from({length:13},()=>[]),ord=[],seen=new Set();
  for(const k of tree){const {i,j}=E[k];adj[i].push([j,k]);adj[j].push([i,k]);}
  function dfs(i){seen.add(i);for(const [j,k] of adj[i])if(!seen.has(j)){dfs(j);ord.push([j,k]);}}
  for(let i=0;i<13;i++)if(!seen.has(i))dfs(i);
  function phase(a){
   let inv=1;while(mod(inv*3**a,M)!==1)inv++;
   const r=n.map(x=>mod(-inv*x,M)), y=Array(E.length), best=Array(17).fill(null);
   function branch(t){
    if(t<free.length){const k=free[t];for(let x=r[k]+M*Math.ceil((-H-r[k])/M);x<=H;x+=M){y[k]=x;branch(t+1);}return;}
    const b=Array(13).fill(0);
    for(const k of free){const {i,j}=E[k];b[i]+=y[k];b[j]-=y[k];}
    for(const [i,k] of ord){const e=E[k],tail=e.i===i;let x=tail?-b[i]:b[i];if(Math.abs(x)>H||mod(x-r[k],M)!==0)return;y[k]=x;b[tail?e.j:e.i]+=b[i];}
    if(b.some((v,i)=>v!==0&&!ord.some(([j])=>j===i)))throw Error('root');
    const h=Math.max(...y.map(Math.abs)),v=Math.max(...y.map((x,k)=>Math.abs(x)===h?Math.sign(x)*(D+n[k]):-Infinity));
    const tflip=y.filter((x,k)=>x<0||x===0&&D+n[k]<0).length;
    const w=[h*40/D,v*40/D]; const cmp=(v,w)=>v[0]-w[0]||v[1]-w[1];
    if(!best[tflip]||cmp(w,best[tflip])<0)best[tflip]=w;
   }
   branch(0);return best;
  }
  out.push(Array.from({length:12},(_,a)=>phase(a)));
 }
 return out;
}
const raw=allCosts(B);
const rows=Array.from({length:12},(_,a)=>{
 let last=[Infinity,Infinity], row=[];
 const cmp=(v,w)=>v[0]-w[0]||v[1]-w[1];
 for(let k=0;k<17;k++){
  const opts=raw.map((t,s)=>[t[a][k],s]).filter(z=>z[0]).sort((p,q)=>cmp(p[0],q[0]));
  if(opts.length&&cmp(opts[0][0],last)<0){last=opts[0][0];row.push([k,opts[0][1],...last]);}
 }
 return row;
});
if(JSON.stringify(rows)!=="[[[0,1,180,-140]],[[0,1,60,-140]],[[0,1,710,-110],[1,1,540,-140],[2,1,350,10],[4,2,320,280]],[[0,1,410,-110],[3,0,408,-56],[4,2,400,160],[6,0,288,-16]],[[0,1,830,-110],[1,1,656,-56],[2,1,425,-65],[4,1,424,16],[5,1,405,-5],[6,0,384,136],[7,1,250,-10]],[[0,1,912,-56],[1,1,540,-140],[4,0,424,-32],[6,2,328,-104],[7,0,240,-560]],[[0,1,824,-56],[1,1,336,16],[5,1,276,-4]],[[0,1,448,-56],[3,1,184,32]],[[0,1,710,-110],[1,1,540,-140],[2,1,496,-56],[4,2,480,320],[5,1,408,32],[6,2,320,280],[7,0,296,104]],[[0,1,512,-56],[3,1,410,-110],[4,2,400,160],[5,0,360,-320],[6,0,272,104]],[[0,1,830,-110],[1,1,425,-65],[3,1,405,-5],[4,0,384,-176],[5,1,344,-56],[7,2,304,-16]],[[0,1,540,-140],[3,0,432,-104],[4,0,288,-56]]]")throw Error('frontier');
```
