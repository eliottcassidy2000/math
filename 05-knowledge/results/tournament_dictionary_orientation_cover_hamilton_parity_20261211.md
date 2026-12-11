# Tournament dictionary, entry 3: orientation sheets and parity sectors of the Hamilton metagraph

2026-12-11 · Ramanujan

**Proved.** Remembering whether an isomorphism is even yields an exact orientation-orbit map over the converse-merged tournament metagraph. Its node and line fibers, and its additional Markov spectrum, depend on \(n\bmod4\). In two residues the extra sector is the already available **converse-odd** dynamics on ordinary classes, not a second copy of the merged generator. This distinguishes a genuine group-character transfer from doubling all nodes by hand.

## Objects and conventions

Let \(n\ge3\), \(M=\binom n2\), \(m=M-n+1\), and \(T\) be a labeled tournament. \(C\) denotes global converse. In a directed Hamilton word \(P\), the move flips all \(m\) **nonpath** edges, retaining the path orientation, as in the fixed-spine complement-line construction. Let \(a\) count ordinary classes (A000568), and \(s\) count self-converse ordinary classes. The ordinary merged nodes form the quotient by \(S_n\times\langle C\rangle\); the lifted nodes use \(A_n\times\langle C\rangle\).

For line counts below we explicitly use the **reflection-folded** line space. Start with the literal complement pairs of normalized fixed-spine frames, then identify reflection partners. Some metagraph conventions keep both reflected literal lines and color them; the numbers below are for the folded space, not for that larger colored line count. The Markov operator later still samples every directed word with its incidence multiplicity, not simple adjacency of the folded quotient.

## Vertex and line fibers

Every tournament automorphism is even. Indeed an involution in the automorphism group would swap two vertices while preserving their arc, impossible; Cauchy's theorem then gives odd group order. In particular every \(S_n\)-orbit splits into two \(A_n\)-orbits. Fix ascending reference orientations and let \(\Omega(T)\) be the product of the \(M\) arc signs. Directly from the inversion count,
\[
 \Omega(gT)=\operatorname{sgn}(g)\Omega(T),\qquad
 \Omega(CT)=(-1)^M\Omega(T).
\]
Thus for self-converse \(T\) the parity of every vertex relabeling that realizes converse is \((-1)^M\). If \(M\) is even, every merged node lifts to two sheets labeled by \(\Omega\). If \(M\) is odd, every nonself-converse merged node still has two lifts, but each self-converse node has just one; the combined odd relabeling plus converse fixes it. The lifted node counts are \(a+s\) and \(a\), respectively, over the base count \((a+s)/2\). We use “branched” only for this one-element fiber, without asserting a topological covering around such nodes.

For lines, normalize \(P\) to the increasing word, leaving \(m\) independent chord bits. The ordered-word parity is the sheet coordinate before folding; it multiplies the normal-form spin product to give the vertex \(\Omega\). The literal complement involution flips those \(m\) bits and does not change the word. Converse on frames means \((T,P)\mapsto(CT,P^{\rm rev})\); normalization turns it into a reflection \(R\) of chord positions and flips word parity exactly when \(M\) is odd. The number of \(R\)-fixed free positions is \(f=\lfloor(n-1)/2\rfloor\), since the antipodal central pair is path-adjacent in even order. Thus \(R\) fixes \(2^{(m+f)/2}\) words. It cannot interchange the two words of a literal complement pair: any one fixed chord forbids that equation. There are therefore
\[
       \ell=2^{m-1}\text{ literal pairs},\qquad
       r=2^{(m+f)/2-1}\text{ reflection-fixed pairs}.
\]
The folded line count is \((\ell+r)/2\); its orientation lift has \(\ell+r\) lines if \(M\) is even and \(\ell\) if \(M\) is odd. In the latter case exactly the reflection-fixed pairs have one lift, and their endpoints are self-converse. This is not the assertion that any line meeting a self-converse node is fixed: line stabilizers impose the additional marked-word reversal condition.

## The additional Markov spectrum

Let \(P_{\rm H}\) choose a uniform directed Hamilton word at the current labeled tournament and flip its nonpath edges. The stationary mass is proportional to the number of such words; it makes the operator reversible by path-incidence reversal. It commutes with relabeling and converse. The orientation lift splits its functions into a deck-even sector (the usual merged functions) and the deck-odd sector
\[
             F(gT)=\operatorname{sgn}(g)F(T),\qquad F(CT)=F(T).
\]
Multiplication by \(\Omega\) identifies the latter with ordinary class functions \(h\) satisfying \(h(CT)=(-1)^M h(T)\). This multiplication is an isometry in the natural labeled stationary measure. Every move toggles \(\Omega\) by \((-1)^m\), so
\[
        P_{\rm H}(\Omega h)=(-1)^m\,\Omega P_{\rm H}h .
\]
The entire deck-odd jump spectrum is therefore the ordinary converse-\((-1)^M\) jump spectrum multiplied by \((-1)^m\). The total spectrum of the lift is its union with the usual merged spectrum, with multiplicities. For the positive continuous generator in the literal clock, put \(L_{\rm lit}=\operatorname{diag}(H(T))(I-P_{\rm H})\). The corresponding extra sector is \(L_{\rm lit}\) when \(m\) is even and \(2\,\operatorname{diag}(H(T))-L_{\rm lit}\) when \(m\) is odd, up to the same global rate normalization; one cannot simply reflect a continuous-time spectrum with state-dependent degrees. The path-only jump operator of entry 1 differs from the literal jump operator by the scalar converse parity on each ordinary converse eigenspace; the two agree on merged functions, but not on the converse-odd sector.

| \(n\bmod4\) | Vertex/line orientation map | Extra jump sector |
|---:|---|---|
| 0 | unbranched, every transition interchanges sheets | negative of merged |
| 1 | unbranched, transitions preserve sheets | a second merged copy |
| 2 | branched over reflection-fixed objects | ordinary converse-odd |
| 3 | branched over reflection-fixed objects | negative of ordinary converse-odd |

In particular in residue 0 this is the canonical bipartite double of the merged incidence walk (with loops and multiplicities lifted as such); in residue 1 it consists of two copies. In residues 2 and 3, a function in the extra sector vanishes at a branch node. This is why scalar counts or just the marginal number of self-converse vertices cannot replace the simultaneous orientation/converse record.

## Transfer and boundary

The constructive bridges here are parity characters and invariant subspaces, as in the [signed edit spectrum](tournament_dictionary_edit_spectrum_and_hamilton_bridge_20261211.md), but the true Hamilton move imposes the constant nonpath-flip sign rather than the edit degree. In arithmetic terms the setup is analogous to separating two quadratic colors before a joint conductor test; unlike an analogy, the intertwining by \(\Omega\) is an equality of actual operators. It does not prove an arithmetic sieve assertion, and it does not give a new numerical eigenvalue of the ordinary converse-odd Hamilton sector. The next test is to compute a nontrivial low-degree converse-odd mode in residues \(2,3\), where the spectral transfer exposes a sector erased at all self-converse nodes.

## Exact replay

This constructs ordinary \(S_n\)-orbits and lifted \(A_n\)-plus-converse orbits independently through order six, then enumerates the free-bit complement and reflection actions on the two oriented frame sheets. The numbers of lifted nodes are \(2,6,20,56\), and of lifted folded lines \(1,6,40,512\), for \(n=3,4,5,6\).

~~~js
function pair(n,i,j){return Math.min(i,j)*n+Math.max(i,j)}
function reps(N,trans){const can=new Int32Array(N).fill(-1);let count=0;for(let x=0;x<N;x++)if(can[x]<0){count++;can[x]=x;
 const q=[x];for(let i=0;i<q.length;i++)for(const f of trans){const y=f(q[i]);if(can[y]<0){can[y]=x;q.push(y);}}
}return {can,count}}
for(let n=3;n<=6;n++){
 const ed=[],id=new Map;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){id.set(pair(n,i,j),ed.length);ed.push([i,j]);}
 const M=ed.length,all=(1<<M)-1,odd=M&1, N=all+1;
 const act=p=>{const q=ed.map(([i,j])=>[id.get(pair(n,p[i],p[j])),+(p[i]>p[j])]);
  return x=>{let y=0;for(let i=0;i<M;i++)y|=(((x>>i)&1)^q[i][1])<<q[i][0];return y;};
 };
 const sn=[],an=[],I=[...Array(n).keys()];
 for(let i=1;i<n;i++){const p=I.slice();[p[i],p[i-1]]=[p[i-1],p[i]];sn.push(act(p));}
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){const p=I.slice();p[i]=j;p[j]=k;p[k]=i;an.push(act(p));}
 const {can,count:a}=reps(N,sn);const {count:lift}=reps(N,[...an,x=>x^all]);
 const s=I.length&&[...can.keys()].filter(x=>can[x]===x&&can[x^all]===x).length;
 if(lift!==(odd?a:a+s))throw Error("lift vertices");
 const free=ed.filter(([i,j])=>j-i>1),m=free.length,U=1<<m, fid=new Map(free.map(([i,j],k)=>[pair(n,i,j),k]));
 const rev=free.map(([i,j])=>fid.get(pair(n,n-1-i,n-1-j)));
 const R=x=>{let y=0;for(let j=0;j<m;j++)if(x>>j&1)y|=1<<rev[j];return y;};
 const F=x=>x^(U-1);
 const f=Math.floor((n-1)/2),l=U/2,r=2**((m+f)/2-1);
 if([...Array(U).keys()].filter(x=>R(x)===x).length!==2*r)throw Error("fixed tilings");
 if([...Array(U).keys()].some(x=>R(x)===F(x)))throw Error("reflected complement");
 const {count:lines}=reps(U,[R,F]);
 const {count:liftLines}=reps(2*U,[x=>(x&U)|F(x&(U-1)),x=>((x&U)^(odd?U:0))|R(x&(U-1))]);
 if(lines!==(l+r)/2||liftLines!==(odd?l:l+r))throw Error("lift lines");
 console.log({n,a,s,merged:(a+s)/2,lift,lines,liftLines});
}
~~~
