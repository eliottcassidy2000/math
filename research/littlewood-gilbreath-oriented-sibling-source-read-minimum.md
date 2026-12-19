# Mod-8 direction lowers the Gilbreath source-read budget to 222

Apply [Riemann's exact reverse allowance](https://github.com/eliottcassidy2000/math/blob/f1f77999016cc4a52858fd1dca8a19dfa1fd3aac/research/riemann-gilbreath-sibling-observer-dual-source-read-minimum.md) to the same 8,192 prime half-gaps (3 through 84,053, source cap 36), but use the residue of the **child** to decide which edge can carry a witness. Exactly **222**, not 2,348, source values must then be revealed to certify all 8,191 later wall cells. The improvement uses the same measured mod-8 color of every cell, with no additional color reads. It is a minimum for this one-sided path observer, not an information-theoretic minimum over all possible observers.

Let a,b be the parents and v=|a−b| the child. Write c_z for the residue of z in [0,M−1] and any candidate upper bound as c_z+M q_z. Keep the edge from v to a if and only if c_a−c_b ≡ c_v mod M. The reverse edge from v to b is tested analogously. At least one edge survives since the true subtraction has a sign; both can survive only when 2c_v≡0 mod M. In particular modulo 2 there is no orientation gain. On a kept edge the quotient toll (c_v+c_b−c_a)/M is an exact integer, either zero or one. This is because every admissible edge has numerator between −M+1 and 2M−2. With the sibling residue as a lower bound, the forward upper quotient at v is the maximum of the parent upper quotient minus toll over **only** kept edges. No additional rounding is needed.

As in the reverse allowance argument, put floor((1−c_v)/M) at each later wall site. Take the minimum over outgoing allowances as they are delivered to the preceding row, adding the corresponding toll and refusing any edge that failed the congruence. Expanding the max along backward paths proves that the wall tests hold exactly when every source quotient lies below its propagated allowance. Thus a source whose cap exceeds its allowance must be measured; if all exact values meet their allowances, that very set suffices. In this example both conditions hold for the 222 indicated sources mod 8. With mod 4, even all source reads fail this one-sided test: 40 source allowances would still be exceeded. With mod 2 that count is 1,158. These are counts of source inequalities, not counts of failing wall cells.

The link to the binary automaton and the open arithmetic step stay separate: mod 2 is the staggered XOR evolution, but the useful orientation first appears in higher colors. The complete color bank here comes from the true absolute-difference fold. Reducing the read count does not independently construct those colors from prime structure, bound them for every prime prefix, or prove Gilbreath.

## The exact local limit: duplicated ancestors

If source lower bounds are only their canonical residues, carrying two endpoints forward rather than one cannot improve this observer *locally*. More precisely, replace the shared triangular graph by its backward binary tree, giving different appearances of the same source independent choices in their residue progressions. Every node then attains exactly all values c,c+M,…,U. Induct on the tree. On a retained orientation the difference of the two independent progressions fills the progression between the minimum and maximum signed differences. Its minimum before requiring nonnegativity is at most the difference of the two canonical parent residues, which is between −M+1 and M−1; its first nonnegative representative, when the branch is feasible, is therefore exactly c. A branch whose maximum is negative contributes nothing. The union over branches is consequently a single progression with the upper bound used above. This is why a second interval endpoint by itself cannot improve the path budget.

Yet identifying repeated ancestors can tighten the bound in only **three** source sites. For every M≥3 take cap M+1 and residue rows

    0 1 2
     1 1
      0

Both depth-one colors force the signed differences to be y−x and z−y, respectively. Since z=2 under the cap, this forces y=1 and then x=0, so the true shared triangle has apex 0. The backward tree allows the left copy of y to be M+1 and the right copy to be 1; with x=0 and z=2 it gives apex M. Thus M is not a loose validator error: it is the exact price of forgetting that the two middle-parent copies refer to the same input. A stronger certificate can target overlap consistency, not just sharpen bounds at individual gates.

## Exact replay

~~~js
const K=8192,p=[],is=new Uint8Array(85000);
for(let n=2;n<is.length&&p.length<K+2;n++)if(!is[n]){p.push(n);for(let j=n*n;j<is.length;j+=n)is[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)), H=Math.max(...a);
const ar=a.slice(), rows=[Uint8Array.from(a,x=>x&7)];
for(let t=1;t<K;t++){const row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);row[i]=ar[i]&7;}rows.push(row);}
const stats=[];
for(const M of [2,4,8]){
 const mask=M-1, A=new Int16Array(K).fill(30000);
 for(let t=K-1;t>=1;t--){
 const r=rows[t],s=rows[t-1]; A[0]=Math.min(A[0],Math.floor((1-(r[0]&mask))/M));let prev=30000;
 for(let i=0;i<r.length;i++){
 let aa=s[i]&mask,bb=s[i+1]&mask,c=r[i]&mask,b=A[i];
 A[i]=Math.min(prev,((aa-bb)&mask)===c?b+(c+bb-aa)/M:30000);
 prev=((bb-aa)&mask)===c?b+(c+aa-bb)/M:30000;
 } A[r.length]=prev;
 }
 const need=[],fail=[];for(let i=0;i<K;i++){
 if(Math.floor(a[i]/M)>A[i])fail.push(i);
 if(Math.floor((H-(a[i]&mask))/M)>A[i])need.push(i);
 }
 stats.push({M,mandatory:need.length,infeasibleEvenAll:fail.length});
}
if(H!==36||p.at(-1)!==84053||stats.map(x=>[x.mandatory,x.infeasibleEvenAll].join(":")).join()!=="4410:1158,494:40,222:0")throw Error("unexpected replay");
console.log({K,H,end:p.at(-1),stats});
~~~
