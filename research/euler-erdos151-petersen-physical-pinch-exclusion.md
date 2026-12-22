# Petersen cannot realize the fully pinched square-free collar

This extends [the two-pentagon constraint](https://github.com/eliottcassidy2000/math/commit/5246c7b06f2571eaace44bb5e723a9c52e1076f5). In a fully pinched cubic physical component of girth five, encode one matching bit per connector. Every corner i sees four distinct named closers at its four high neighbors, and therefore exhausts its four low arms. The C4 collar also forces this named return: for each high neighbor v, follow v's opposite pairing from i to f, then f's actual matched pairing from v to x. The pair ix cannot be a face edge (it would require a second witness to the same closer, creating a square). If ix is one of the known closing edges, fine. Otherwise it must be the unique extra high center z_i. These conclusions use the physical page-cap-four collar, not an arbitrary abstract ribbon.

Enumerate the 32,768 twist words for the Petersen graph with edge ordering in the code. Only words 9383 and 23384 satisfy single-center closure. Their forced center map contains the directed paths 0→8→10 and 0→10→8, respectively, so neither map is reciprocal. In a real host, symmetry of high-edge adjacency and uniqueness of the extra center at each fully pinched end force z_(z_i)=i whenever both centers are already forced. Thus Petersen is excluded as a physical component. The code also checks one twelve-vertex graph for which some edges have two pentagons, but none meeting only at the edge; all of its sewings fail even single-center closure.

The latter graph illustrates why two pentagons alone do not invoke the [Ricci-flat cubic classification](https://researchportal.tuni.fi/en/publications/ricci-flat-cubic-graphs-with-girth-five/). For the Petersen exclusion no general classification is needed. Triplex, dodecahedron, and unrestricted square-free cubic components are not resolved by this computation.

```js
function check(n,E){const m=E.length,A=Array.from({length:n},()=>[]);E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i);});const end=(e,v)=>E[e][0]^E[e][1]^v, adj=(e,f)=>E[e].some(u=>E[f].includes(u)),ky=(e,f)=>Math.min(e,f)*m+Math.max(e,f);let results={closure:0,recip:0,full:0};let sample, survivors=[];
 for(let t=0;t<1<<m;t++){
 let low=new Set(), opposite=Array.from({length:m},()=>new Int16Array(m).fill(-1)), matched=Array.from({length:m},()=>new Int16Array(m).fill(-1)), good=true;
 for(let e=0;e<m;e++){let [u,v]=E[e],P=A[u].filter(f=>f!==e),Q=A[v].filter(f=>f!==e);for(let j=0;j<2;j++){let p=P[j],q=Q[j^(t>>e&1)],r=Q[1^j^(t>>e&1)];if(low.has(ky(p,q))){good=false;break;}low.add(ky(p,q));opposite[e][p]=r;opposite[e][r]=p;matched[e][p]=q;matched[e][q]=p;}if(!good)break;}
 if(!good)continue;
 const z=new Int16Array(m).fill(-1);
 outer:for(let i=0;i<m;i++)for(let u of E[i])for(let v of A[u])if(v!==i){let f=opposite[v][i],x=matched[f][v];if(adj(i,x)){good=false;break outer;}if(low.has(ky(i,x)))continue;if(z[i]<0)z[i]=x;else if(z[i]!==x){good=false;break outer;}}
 if(!good)continue;results.closure++;survivors.push({t,z:[...z]});
 for(let i=0;i<m;i++)if(z[i]>=0&&z[z[i]]>=0&&z[z[i]]!==i){good=false;break;}
 if(!good)continue;results.recip++;sample??={t,z:[...z]};
 // physical interface + forced center edges cannot exceed graph bounds
 let B=Array.from({length:m},()=>new Set);function add(i,j){B[i].add(j);B[j].add(i);}
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(adj(i,j)||low.has(ky(i,j)))add(i,j);
 for(let i=0;i<m;i++)if(z[i]>=0)add(i,z[i]);
 if(B.some(a=>a.size>9))continue;
 for(let i=0;i<m&&good;i++)for(let j of B[i])if(i<j){let c=[...B[i]].filter(k=>B[j].has(k));if(c.length>4||c.some((a,k)=>c.slice(k+1).some(b=>B[a].has(b)))){good=false;break;}}
 if(good)results.full++;
 }
 return {n,m,results,survivors};
}
const P=Array.from({length:5},(_,i)=>[[i,(i+1)%5],[i,5+i],[5+i,5+(i+2)%5]]).flat();
const Q=[[0,1],[0,2],[0,3],[1,4],[1,5],[2,6],[2,7],[3,8],[3,9],[4,6],[4,8],[5,7],[5,9],[6,10],[9,10],[7,11],[8,11],[10,11]];
const p=check(10,P),q=check(12,Q);
if(p.results.closure!==2||p.results.recip!==0||q.results.closure!==0)throw Error("unexpected census");
console.log({p,q});
```

Archive connections: [Petersen–dodecahedron nonsplit seam](https://github.com/eliottcassidy2000/math/commit/456a1a7506761b077a1d72d085c50a8c86957707) keeps reciprocal corners, [sharp six-cycle phase correction](https://github.com/eliottcassidy2000/math/commit/661419646a8f9312978be0ab85d6915d73972426) suggests testing the extra-center cycle rather than just counting compatible pairs, and [classical cut-side permutohedron](https://github.com/eliottcassidy2000/math/commit/f22284c4100fe9f9a23169122e588acf11ce5143) suggests separating the sewing register from its symmetric physical closure.
