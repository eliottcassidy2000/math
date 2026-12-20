# Exact unit page-spread classification for rectangular omission hosts

In the [two-sided single-omission host](heraclitus-erdos-two-sided-single-omission-joint-floor-cap.md), let \(a\ge0\) vertices each omit one vertex from a shore of size \(b\ge2\) and one from a shore of size \(c\ge2\). If \(N_{ij}\) counts omitted pairs and \(u_i,v_j\) are its margins, the page board is
\[
 P_{ij}=a-u_i-v_j+N_{ij}.
\]
Put \(B=bc\). The spread of \(P\) can be at most one **if and only if** the residue of \(a\) modulo \(B\) lies in
\[
 \{0,\ \pm1\}\ \cup\
 \{j\operatorname{lcm}(b,c):j\in\mathbb Z\}\ \cup\
 \{\pm d:0<d<b,\ c\mid d\}\ \cup\
 \{\pm d:0<d<c,\ b\mid d\}
 \pmod B.
\]
In particular for \(b\le c\) the first small-residue family is empty. Spread zero is possible exactly when \(B\mid a\). At \(b=c\) this recovers the [square classification](cauchy-erdos-square-omission-unit-page-spread.md). For example the \(3\times4\) shore gives residues \(0,1,3,9,11\) modulo 12, not all multiples of 3.

## Necessity for shores at least three

Assume \(P=m+Y\), with \(Y\) binary. Its row and column totals are \((c-1)(a-u_i)\) and \((b-1)(a-v_j)\). Since \(2(c-1)>c\) and \(2(b-1)>b\), each omission margin takes at most two consecutive integers. Write \(a=bq+r=ch+s\), \(0\le r<b,0\le s<c\). If both margins are constant then \(b,c\mid a\). Otherwise a mixed row margin has low-row degrees \(R\) in \(Y\) and high-row degrees \(R-(c-1)\), so \(R=c-1\) or \(R=c\). The analogous mixed column degrees are \(S=b-1\) or \(S=b\).

When both are mixed, an empty high row and a full low column are incompatible, as are a full low row and an empty high column. If \(R=c-1,S=b-1\), the high rows and columns are empty, and the low rows and columns demand \(c-1\) and \(b-1\) ones; this forces \(r=s=1\). Then \(Y\) is the all-ones low-by-low rectangle. If \(R=c,S=b\), the low rows and columns are full; the high rows and columns have degree one, forcing \(r=b-1,s=c-1\), and \(Y\) is all ones except the high-by-high rectangle. From
\[
 N_{ij}=(m-a+q+h)+\mathbf1_{\{i\text{ high}\}}+
          \mathbf1_{\{j\text{ high}\}}+Y_{ij},
\]
the resulting sum of \(N\) is a multiple of \(bc\) plus one in the first case and minus one in the second.

When only rows are mixed, \(c\mid a\). Set \(k=m-a+q+h\). If \(R=c-1\), each high row of \(N\) is constantly \(k+1\), giving \(q+1\equiv0\pmod c\). Thus \(a\equiv-(b-r)\pmod{bc}\), with \(c\mid b-r\). If \(R=c\), each low row of \(N\) is constantly \(k+1\), giving \(q\equiv0\pmod c\); thus \(a\equiv r\pmod{bc}\), with \(c\mid r\). This gives the signed small-residue family with \(d<b\); transpose for the other case.

If \(b=2,c>2\), page row \(i\) is \(u_{3-i}-N_{3-i,j}\). The row totals still balance the two omission row margins. Even \(a\) permits equal margins and near-uniform row entries. For odd \(a=2q+1\) use the same two choices of low-row degree \(R\) in \(Y\). The row identities force \(q\equiv 0\) or \(-1\pmod c\), hence \(a\equiv\pm1\pmod{2c}\), with no assumption on column margins. These are precisely the stated classes for size two, including every even residue. For \(b=c=2\), the page board is simply a permutation of the entries of \(N\).

## Constructions and flatness

A uniform layer of omissions adds the same number of pages everywhere, so reduce \(a\) modulo \(bc\). If \(b,c\mid a\), place a near-uniform omission matrix with constant margins: in the residue layer, allot exactly \(a/b\) successive entries of a cyclic column list to each row, continuing the column list across rows. No row uses a column twice, and each column receives exactly \(a/c\) entries. Then the page spread is just the omission-entry spread.

For residue \(1\), use a single omitted pair. For \(0<d<b\) divisible by \(c\), use a single omission in each of \(d\) distinct rows, distributing them evenly among the columns. The margin \(v_j\) is constant while \(u_i\) is 0 or 1, and \(N_{ij}\) is zero except for a single 1 in each high row. Thus \(P\) has at most two consecutive values. Transpose for \(d<c\) divisible by \(b\). Negative residues are complements within a uniform layer: complementing \(N\) complements \(P\) relative to its constant uniform-page value. These constructions cover all the listed congruences. Finally constant \(P\) forces constant \(u,v\) by its row and column identities and then constant \(N\), so flatness requires \(bc\mid a\).

## Independent finite inversion

The following check enumerates possible binary page boards and reconstructs the omission counts from their forced margins. It checked 316 cases over 13 shore shapes and two full residue periods, including size two. The row/column formulas follow from the host, not from a new result on either Erdős problem in unrestricted graphs.

~~~js
function predicted(a,b,c){const z=a%(b*c);return a%b===0&&a%c===0||z===1||z===b*c-1||a%c===0&&Math.min(z,b*c-z)<b||a%b===0&&Math.min(z,b*c-z)<c;}
function exact(a,b,c){const p=Math.floor(a*(b-1)*(c-1)/(b*c)),total=a*(b-1)*(c-1)-p*b*c,N=b*c,R=Array(b).fill(0),C=Array(c).fill(0),Y=new Uint8Array(N);
function go(i,t){if(t<0||t>N-i)return false;if(i===N){
const u=R.map(x=>a-(c*p+x)/(c-1)),v=C.map(x=>a-(b*p+x)/(b-1));if([...u,...v].some(x=>x<0||!Number.isInteger(x)))return false;
return Y.every((y,j)=>p+y-a+u[Math.floor(j/c)]+v[j%c]>=0);
}if(go(i+1,t))return true;Y[i]=1;R[Math.floor(i/c)]++;C[i%c]++;const ok=go(i+1,t-1);Y[i]=0;R[Math.floor(i/c)]--;C[i%c]--;return ok;}
return go(0,total);}

let count=0;
for(let b=2;b<=5;b++)for(let c=b;c<=9;c++)if(b*c<=19)
  for(let a=0;a<2*b*c;a++){
    if(predicted(a,b,c)!==exact(a,b,c))throw Error([a,b,c]);count++;
  }
console.log(count);
~~~
