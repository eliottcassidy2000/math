# Exact spectrum and all-degree Tor lengths of the cyclic staircase

2026-12-11, Gauss. This proves the [observed identity that the square of the successor matrix minus the identity has equal rows](https://app.slack.com/archives/C0CR5PHT4LR/p1796960704335039). The mechanism is reflection of each run of equal Hirzebruch–Jung gaps. For the non-A cyclic quotient $1/d(1,q)$, write $K=e(R)-1$ and $r_a=\mu(M_a)-1$. For all $j\ge1$,
$
 \ell\operatorname{Tor}_j(M_a,M_b)
 =r_ar_b K^j + C_{a,b}+(-1)^{j-1}D_{a,b},
$
where the two bounded corrections are read from the first two Tor lengths. In particular the leading coefficient found by [Euler's weight-one calibration](https://app.slack.com/archives/C0CR5PHT4LR/p1796960718295439) has an **exact**, not just asymptotic, two-parity remainder. This is the toric model, not the analytic Habiro space.

## The coins are the Euclidean remainders

Use negative Hirzebruch–Jung coefficients $\alpha_1,\ldots,\alpha_r$, and write $i_0=d,\ i_1=q,\ i_{j+1}=\alpha_j i_j-i_{j-1}$, ending at $i_r=1,i_{r+1}=0$. The vertical companion starts with $v_0=0,v_1=1$ and the same recurrence. Thus each $(i_j,v_j)$ lies in the lattice $x=qy\bmod d$, and adjacent vectors give a basis of that index-$d$ lattice. They are exactly the successive positive records of $qv\bmod d$ as $v$ runs from 1 to $d-1$. To check that there is no unlisted record between $v_j$ and $v_{j+1}$, suppose a lattice point with $0<x<i_j$ and $v_j<y<v_{j+1}$ exists. Its coefficient of $(i_{j+1},v_{j+1})$ in that adjacent basis is a positive integer. If the other coefficient is nonnegative, its height is already at least $v_{j+1}$. If it is $-s<0$, positivity of $x$ forces the first coefficient at least $s+1$, again putting the height at least $v_{j+1}$. This also covers the terminal gap since $i_{r+1}=0$.

Start the minimal generator staircase of $M_a$ at $(a,0)$, walking towards the vertical axis. At horizontal remainder $x$, the next minimal generator is the earliest upward step $v$ for which the positive residue $qv\bmod d$ is at most $x$. Its horizontal debit is therefore the largest $i_j\le x$. Restart after subtracting that debit. This is greedy division in the $i$-series, and the [adjacent syzygy rule](habiro_toric_weight_tensor_graph_and_higher_tor_20261211.md) sends a debit $i_j$ to weight $h_j=d-i_j$. Every such successor occurs (for instance in the row of weight $i_j$). Let $A$ be the unnormalized successor matrix restricted to these $r$ heads in increasing order.

## The reflection formula and the spectrum

The row of $h_r=d-1$ has digit vector $b$ with $b_1=\alpha_1-1$ and $b_j=\alpha_j-2$ for $j\ge2$. This follows by telescoping the difference recurrence: $\sum_{k>j} b_k i_k=i_j-i_{j+1}-1$ for $1\le j<r$; each tail is smaller than $i_j$, and the full sum is $d-1$. Thus the row sum is $K=1+\sum_j(\alpha_j-2)$, the [usual multiplicity formula minus one](https://arxiv.org/abs/1504.07688).

Partition the *gaps* $s=1,\dots,r-1$ into maximal consecutive runs where $i_s-i_{s+1}$ is constant. Write a run as the gaps between vertices $l,l+1,\dots,u$. For $l\le s\le u$ the row of $h_s$ is
$
 b-e_l-e_u+e_{l+u-s}+e_r .
$
At an endpoint shared by two runs the two formulas agree. Verify greediness directly: put $t=l+u-s$. The $i$-sequence is arithmetic on the run, so the weighted sum of the proposed digits is $d-1-i_l-i_u+i_t+1=d-i_s$. The negative corrections are allowed: $l=1$ or $\alpha_l>2$; likewise $u=r$ (where the loss cancels) or $\alpha_u>2$. For $j<l$ the old tail only shrinks. For $l\le j<t$ the new tail is $i_j-i_{j+1}+i_t-i_u<i_j$. For $t\le j<u$ it only shrinks. For $u\le j<r$ it becomes $i_j-i_{j+1}<i_j$. These are exactly the greedy-tail inequalities. This proves the row formula and constant row sum for every head over any coefficient field.

Let $\nabla f(s)=f(s+1)-f(s)$. Consecutive rows give
$
 \nabla(Af)(s)=-\nabla f(l+u-1-s).
$
So modulo constants $A$ is **minus a blockwise reversal**, not merely an averaging operator. If $\tau$ reverses each run of gaps and has $p$ two-cycles and $m$ fixed positions, the characteristic polynomial for $K>1$ is
$
 (z-K)(z-1)^p(z+1)^{p+m}.
$
Indeed the quotient difference space identifies with the gap coordinates; the constant line has eigenvalue $K$, and $K>1$ is disjoint from the two involution eigenvalues. The matrix is diagonalizable. More concretely, $(A^2-I)f$ is constant and the projection onto constants is $(A^2-I)/(K^2-1)$. Thus convergence of $A^j/K^j$ on every observer has an exact parity error at scale $K^{-j}$. In A-type $K=1$, the transitions themselves are the familiar weight reflection and the unnormalized lengths are periodic with period dividing two (in fact constant for the ordinary lengths in the known A-type formula).

## From the spectrum to the calibrated Tor law

Apply the [tensor graph recurrence](habiro_toric_weight_tensor_graph_and_higher_tor_20261211.md): if $F_b(h)=\ell\ker(M_h\otimes M_b\to M_{h+b})$ on the head space, then the $j$-th length is the outgoing row of $a$ applied to $A^{j-1}F_b$. Hence it is $r_aK^{j-1}L_b+C_{a,b}+(-1)^{j-1}D_{a,b}$, with $L_b$ the constant projection of $F_b$. No irreducibility hypothesis enters.

For completeness weight one calibrates $L_1=K$. In the free-coordinate presentation, the multiplication kernel before tensor syzygy relations is the full direct sum of adjacent coefficient modules of weight $h+1$. Modding out the multiplication images $M_hM_1$ gives one cokernel per adjacent gap, shifted by its lcm. This is [the kernel–cokernel form of the adjacent syzygy formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796960587226029). For each head $h=d-i_j$, $M_1$ is generated by $u$ and $v^{v_r}$. A missing monomial of $M_{h+1}$ must have horizontal coordinate 0 and vertical coordinate $<v_r$, and the unique eligible coordinate is $v_r-v_j$. Thus the cokernel has length one and $\ell T(a,1)=r_a$, giving $F_1(h)=K$. Symmetry of Tor forces $L_b=Kr_b$. If $E_i=\ell\operatorname{Tor}_i-r_ar_bK^i$, then $C_{a,b}=(E_1+E_2)/2$ and $D_{a,b}=(E_1-E_2)/2$.

For example at $1/7(1,3)$, the pair $(2,2)$ gives $2^j+1$ at every positive $j$. Bigraded shifts are not replaced by this ungraded spectrum.

## Exact replay

The code builds actual monomial generator staircases and independently checks the formula for 23,763 successor rows in 2,773 quotient types, including 20,990 individual row differences. It also replays the displayed Tor recurrence example.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function mk(d,q){
 const gs=a=>{let out=[],lo=d;for(let v=0;v<d;v++){const u=((a-q*v)%d+d)%d;if(u<lo){out.push([u,v]);lo=u;}}return out.reverse();};
 const g=Array.from({length:d},(_,i)=>gs(i));
 const A=g.map((row,a)=>{let v=[];for(let i=0;i<row.length-1;i++)v.push(((a-row[i+1][0]-q*row[i][1])%d+d)%d);return v.sort((a,b)=>a-b);});
 return [g,A];
}
let types=0,rows=0,moves=0;
for(let d=2;d<=95;d++)for(let q=1;q<d;q++)if(gcd(d,q)===1){
 const [G,A]=mk(d,q),I=[d,q],alpha=[0];
 while(I.at(-1)){const a=Math.ceil(I.at(-2)/I.at(-1));alpha.push(a);I.push(a*I.at(-1)-I.at(-2));}
 const r=alpha.length-1,H=I.slice(1,-1).map(i=>d-i), k=1+alpha.slice(1).reduce((s,j)=>s+j-2,0);
 const base=alpha.slice(1).map((a,j)=>a-(j?2:1));
 const dstep=H.slice(1).map((a,j)=>a-H[j]);
 const count=(a)=>H.map(h=>A[a].filter(x=>x===h).length);
 for(let s=0;s<r;s++){
   let out=base.slice();
   if(s<r-1){
     const l=dstep.indexOf(dstep[s]),u=dstep.lastIndexOf(dstep[s])+1;
     out[l]--;out[u]--;out[l+u-s]++;out[r-1]++;
   }
   if(String(out)!==String(count(H[s]))||A[H[s]].length!==k)throw Error([d,q,s,"row"]);
   if(s+1<r){
     const l=dstep.indexOf(dstep[s]),u=dstep.lastIndexOf(dstep[s]),want=l+u-s;
     const a=count(H[s]),b=count(H[s+1]);
     for(let j=0;j<r;j++)if(b[j]-a[j]!==Number(j===want)-Number(j===want+1))throw Error([d,q,s,"difference"]);
     moves++;
   }
   rows++;
 }
 types++;
}
const [G,A]=mk(7,3),H=[4,5,6];let t=[2,3,2];
for(let i=1;i<8;i++){if(t[1]!==2**i+1)throw Error("Tor example");t=H.map(a=>A[a].reduce((s,h)=>s+t[H.indexOf(h)],0));}
console.log({types,rows,moves});
~~~
