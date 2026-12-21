# All minimum two-hole certificates for the fixed-wheel crown

The [four-equation minimum](https://github.com/eliottcassidy2000/math/blob/1c44a70b8013053bd7e46f4f519accb0665beff8/research/euclid-gilbreath-crown-global-four-rectangle-minimum.md) has exactly **26** attaining sets among the 58,905 four-subsets of scalar rectangle equations. Fifteen contain [Parmenides's single-equation obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/4690dd41c3d89d6b52fef56f5bc3bed564768cf0/concepts/marked-path-jet-comparison/gilbreath-crown-unique-local-phase-obstruction.md), recovering [Nemenyi’s conditional census](https://github.com/eliottcassidy2000/math/blob/00a4fb4c99e8bc08f92780dbc3cd105e40056ea3/research/nemenyi-gilbreath-crown-four-equation-two-hole-certificate.md); **eleven do not**. Seventeen use primes 13,13,13,19 and nine use 13,13,19,23. All use exactly one mod-19 equation, none uses mod 17. Thus mod 17 can still be allowed to guard composite sites without enforcing any of its phase equations in a shortest obstruction.

The replay marks positive witnesses by seeded sampling, then checks the other 252 sets exhaustively. The exhaustive step uses only corners present in the equations. Other corners can all use fully covering phases. An active corner may have all five holes covered, or, at at most one corner, exactly four. When the last residue on a rectangle is assigned, the three earlier residues force a unique value mod that prime; conflicts at a corner prune the branch. Each of the 26 negative instances therefore has an exact finite certificate independent of sample coverage. These are guard-chart constraints, not claims about actual prime occurrence.

Number equations by the three lexicographic row pairs, then three lexicographic column pairs, then prime in the order 13,17,19,23, all starting at zero. The 26 four-sets are:
```
0,12,14,27
0,12,15,26
0,12,16,26
0,12,20,26
0,12,26,27
0,12,26,28
0,12,26,32
0,14,24,27
0,15,24,26
0,16,20,26
0,16,24,26
0,20,24,26
0,24,26,27
0,24,26,28
0,24,26,32
0,26,28,32
8,12,26,28
12,14,24,27
12,15,24,26
12,16,24,26
12,20,24,26
12,24,26,27
12,24,26,28
12,24,26,32
12,26,28,32
16,20,24,26
```

```js
const A=[[0,6,10,22,28],[0,6,10,18,28],[0,6,18,22,28]];
const B=[[28,36,46,52,60,66,78],[28,40,42,52,60,66,78],[28,40,46,52,60,66,78]];
const T=A.flatMap(a=>B.map(b=>[...new Set([...a,...b])]));
const H=T.map(t=>Array.from({length:40},(_,i)=>2*i)
  .filter(o=>!t.includes(o)&&[3,5,7,11].every(p=>(271+o)%p)));
const P=[13,17,19,23], pop=x=>x.toString(2).replaceAll("0","").length;
const mask=(k,p,r)=>H[k].reduce((s,o,j)=>(r+o)%p?s:s|(1n<<BigInt(5*k+j)),0n);
const safe=(k,p,r)=>T[k].every(o=>(o+r)%p);
const R=P.map(p=>Array.from({length:p},(_,i)=>i)); 
const D=T.map((_,k)=>{let out=[]; const go=(j,u,s)=>{if(j===4){if(pop(s)===5)out.push(u);return}for(const r of R[j])if(safe(k,P[j],r))go(j+1,[...u,r],s|mask(k,P[j],r));};go(0,[],0n);return out;});
const rect=[];for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)rect.push([3*i+a,3*i+b,3*j+a,3*j+b]);

const F=T.map((_,k)=>{const out=[];function go(j,v,s){if(j===4){if(pop(s)===4)out.push(v);return;}
for(const r of R[j])if(safe(k,P[j],r))go(j+1,[...v,r],s|mask(k,P[j],r));}go(0,[],0n);return out;});

const hit=new Uint8Array(36**4), row=[], bits=[];let seed=247;
const rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;};
for(let t=0;t<150000;t++){
 const k=rand(10)-1;
 for(let i=0;i<9;i++){const a=i===k?F[i]:D[i];row[i]=a[rand(a.length)];}
 bits.length=0;
 for(let z=0;z<9;z++){const [a,b,c,d]=rect[z];for(let p=0;p<4;p++)
 if((row[a][p]+row[d][p]-row[b][p]-row[c][p])%P[p]===0)bits.push(4*z+p);}
 for(let i=0;i<bits.length;i++)for(let j=i+1;j<bits.length;j++)
 for(let k=j+1;k<bits.length;k++)for(let l=k+1;l<bits.length;l++)
 hit[((bits[i]*36+bits[j])*36+bits[k])*36+bits[l]]=1;
}
const check=(Q,D,F,rect,P)=>{
 const eq=Q.map(x=>[rect[x>>2],x&3]), active=[...new Set(eq.flatMap(([a])=>a))];
 const row=[];
 let nodes=0;
 for(const loose of [-1,...active]){
   const order=[], seen=new Set(), domain=D.map((d,i)=>i===loose?F[i]:d);
   while(order.length<active.length){
     function weight(v){return eq.reduce((s,[a])=>s+(a.includes(v)?10**a.filter(w=>seen.has(w)).length:0),0)/Math.sqrt(domain[v].length);}
     const v=active.filter(w=>!seen.has(w)).sort((a,b)=>weight(b)-weight(a))[0];order.push(v);seen.add(v);
   }
   const gates=order.map((v,i)=>eq.filter(([a])=>a.includes(v)&&a.every(x=>order.indexOf(x)<=i)));
   function run(i){
     if(i===order.length)return true;
     const v=order[i], want=[-1,-1,-1,-1];
     for(const [a,p] of gates[i]){
       let c=0,z=0;
       for(let j=0;j<4;j++){const sig=(j===0||j===3)?1:-1;
        if(a[j]===v)z=sig;else c+=sig*row[a[j]][p];}
       const r=(((-c*z)%P[p])+P[p])%P[p];
       if(want[p]>=0&&want[p]!==r)return false;want[p]=r;
     }
     for(const t of domain[v]){
       if((want[0]>=0&&t[0]!==want[0])||(want[1]>=0&&t[1]!==want[1])||
          (want[2]>=0&&t[2]!==want[2])||(want[3]>=0&&t[3]!==want[3]))continue;
       row[v]=t;nodes++;if(run(i+1))return true;
     }return false;
   }
   if(run(0))return [true,nodes];
 }
 return [false,nodes];
};
const bad=[];let checked=0;
for(let a=0;a<36;a++)for(let b=a+1;b<36;b++)for(let c=b+1;c<36;c++)for(let d=c+1;d<36;d++){
 if(hit[((a*36+b)*36+c)*36+d])continue;
 checked++;if(!check([a,b,c,d],D,F,rect,P)[0])bad.push([a,b,c,d]);
}
const by={};for(const q of bad){const k=q.map(i=>P[i%4]).sort((a,b)=>a-b).join();by[k]=(by[k]??0)+1;}
if(bad.length!==26||bad.filter(q=>q.includes(24)).length!==15||by["13,13,13,19"]!==17||by["13,13,19,23"]!==9)throw Error("classification");
({checked,bad});
```
