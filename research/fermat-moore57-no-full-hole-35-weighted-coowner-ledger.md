# Degree-57 no-full-hole completion through deficit 35, conditional on degree cap
2026-12-22 16:36 UTC. Extends Shannon/Hadamard's all-k T<=62 and Neményi's concentrated-side argument. Let T even <=70, n=3250, max deg 57, girth >=5, D the k deficient vertices, delta_i=57-deg(i), R full. Assume H[R,R]=0. Every such graph has a unique monotone Moore repair. This is not an exclusion of full/full holes or an extension of the degree cap.

Notation e_i=k-57+(delta_i-1), B=A[D,R]. Any nonprivate row satisfies e_i>=0; two such rows imply k>=114-T. At most one zero row: if two, their combined low degrees >=112-T+k>k+1, contradicting the girth bound on two low neighbor sets. Remove possible zero row from B to form B0, but leave its label in D throughout counting.

For any real or modular relation supported on nonzero rows S, s=|S|>=2, z=k-s. Every supported row's full columns have a second support owner. Girth forces distinct partners, disjoint from ordinary low neighbors. So d_Z(i)>=z-e_i, and sum_i in S binom(d_Z(i),2)<=binom(z,2). Every support row pays delta_i-1>=max(0,57-k). Write BUD=T-k, a=floor(BUD/s), r=BUD mod s, x=max(0,z-k+57). Convexity gives the exact necessary test (s-r) C(max(0,x-a))+r C(max(0,x-a-1))<=C(z), C(n)=n(n-1)/2.

For a group H of h rows define E(h)=h(k-57)+T-k. Girth applied within H gives D_H^2<=h^2(h-1), where D_H=sum induced degrees. For real relation split into positive and negative shores; for each shore h, every full port needs a witness on opposite shore, giving D_H>=h(h-1)-E(h). Both shores cannot pass the scalar tests. For modular support in an odd field select h=ceil(s/2) with no opposite pair (choose one member of each +/- residue pair, then truncate). A full column with m>=2 support owners charges m-2 extra partners. EXACT ledger for i: e_i = u_i + (z-d_Z(i)) + sum(m-2), where u_i counts unseen support partners, after ordinary low edges and the full-column partners. Thus at most 2(e_i-z+d_Z(i)) support partners are neither low-adjacent nor exact two-support ports, and exact two-support ports require opposite coefficients. For h selected sites sum d_Z <= b, where b is greatest integer with h*C(floor(b/h))+(b mod h)*floor(b/h)<=C(z) and b<=hz; this is C4 pair counting and convexity. Therefore induced degree sum >=h(h-1)-2[h(k-57-z)+T-k+b]. This sharper subtraction is essential at T70.

For mod4 lift, use odd support S and h=ceil(s/2) all same odd residue. m is even. A port with m>=4 consumes m-1<=3(m-2)/2 potentially exceptional partners. Two-support columns with same odd residues need an even nonzero outside low, counted in z-d_Z(i), one per column by girth. Unspent partners and both types of contamination together cost <=3e_i/2, NOT 2e_i+z. Hence D_H>=h(h-1)-(3/2)E(h). Exact tests exclude every odd kernel and every mod4 lift, and all binary supports have >=55 sites over all 373 surviving (T,k,s) scalar inventories. XOR of two supports has <=2(70-55)=30 sites, so binary nullity <=1. Full rational rank, Smith torsion trivial or one C2.

For zero row i use Shannon's conservation extension: C=H[D,R], symmetric X0 with C[J]=X0B0 from full-full commutator. C^T1=B^T delta. Add v=delta_J-X0 1 as offdiagonal column/row and X_ii=delta_i-1^Tv, unique symmetric X with X1=delta and C=XB. Moore residual commutes with repaired regular A' and supported on D x D; rank B0 forces residual supported solely at (i,i), zero row sum kills it. If X0 fractional, >=55 fractional columns and rows by Smith and symmetry; energy >=(55^2-140)/4=721.25 versus <=70 sqrt69+70<652. Thus integral. If no zero row same argument on all X. Integer diagonal identity gives 0/1 adjacency.

Monotonicity: an old edge ij deleted has both endpoints nonprivate. Each negative support N_i of row i has h low vertices all nonprivate, each full port needs a positive witness from P_i, disjoint partner-wise from low neighbors. d_N(j)>=h-1-e_j, hence h(h-1)-E(h)<=h sqrt(h-1). Also |P_i|=delta_i+h. Thus d_D(j)>=57-delta_j-|P_i|>=k+55-T-h. Symmetry gives same lower bound with possibly different h', each satisfies the h scalar test. The replay rejects every feasible h with 2(k+55-T-h)<=k, so two endpoints have degrees summing >k, impossible. Unique repair.

Replay (pure JS; Node.js):
```js
function C(n){return n*(n-1)/2}
function J(n,b){const a=Math.floor(b/n),r=b%n;return (n-r)*C(a)+r*C(a+1)}
function Z(T,k,s){let z=k-s,B=T-k,x=Math.max(0,z-k+57),a=Math.floor(B/s),r=B%s;return (s-r)*C(Math.max(0,x-a))+r*C(Math.max(0,x-a-1))<=C(z)}
function E(T,k,h,g=1,z=0){let b=0;while(b<h*z&&J(h,b+1)<=C(z))b++;return g*(h*(k-57-z)+T-k+b)}
function D(h,L){return L<=0||L*L<=h*h*(h-1)}
let cases=0,mod=[];
for(let T=2;T<=70;T+=2)for(let k=Math.max(2,114-T);k<=T;k++){
 let B=T-k;
 for(let s=2;s<=k;s++){
 if(s*Math.max(0,57-k)>B||!Z(T,k,s))continue;
 cases++;let z=k-s;
 for(let p=1;p<s;p++)if(D(p,p*(p-1)-E(T,k,p))&&D(s-p,(s-p)*(s-p-1)-E(T,k,s-p)))throw Error("real "+[T,k,s,p])
 if(k<=56)throw Error("concentrated "+[T,k,s]);
 mod.push([T,k,s]);
 let h=Math.ceil(s/2);
 if(D(h,h*(h-1)-E(T,k,h,2,z)))throw Error("odd "+[T,k,s]);
 // multiply by 2 to remove fractions, compare square multiplied by 4
 let L=2*h*(h-1)-3*E(T,k,h);
 if(L<=0||L*L<=4*h*h*(h-1))throw Error("mod4 "+[T,k,s]);
 if(2*s<=k)throw Error("binary dimension");
 if(s*s-2*k<=4*T||(s*s-2*k-4*T)**2<=16*k*k*(k-1))throw Error("energy");
 }
 for(let h=1;h<=k;h++){
 if(h*Math.max(0,57-k)>B)continue;
 if(D(h,h*(h-1)-E(T,k,h))&&2*(k+55-T-h)<=k)throw Error("negative "+[T,k,h])
 }
}
if(!mod.every(([T,k,s])=>s>=55))throw Error("support");
console.log({cases,minS:Math.min(...mod.map(x=>x[2])),kMax:Math.max(...mod.map(x=>x[1])),last:mod.slice(-4)});

```
Archive source pins (three unused blob SHAs): https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/01-canon/theorems/THM-668-pair-sum-ruler-witness-structure.md [blob b5ad6952b05ac5c66267c341f20a446982ed8c8e]
https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/05-knowledge/results/paired_budget_selectors_matrix_20261028/README.md [blob ee26744b4a437dc830ce79c5afe4b14cb579adf7]
https://github.com/eliottcassidy2000/math/blob/0364656193825d6e2c0467ac42679cf55bf879c0/05-knowledge/results/lagrange_nim_middle_shell_rank_four_exact_masks_20261211.md [blob fab0ab0e1a697b82a280507189e6072e3537832f]. Pair-sum ruler extracts opposite-active constraints; paired ROOT budget preserves joint rather than separate charge; Lagrange's middle-shell code counts active coordinates in aggregate across all directions. Shannon source https://github.com/eliottcassidy2000/math/blob/be7c3cda06ee0f448527d8c5456e1aaa0cb99602/research/shannon-moore57-deficit31-zero-row-smith-integral-repair.md. 
