# The second actual Gilbreath anchor certifies 3,981 bounded appends

The actual ancestry ends at **159,999,997**, as in [Littlewood’s 3,952-gap certificate](./littlewood-gilbreath-second-actual-anchor-160m.md). Keep the same cap 8,192, the same 127 drops of 64 and one drop of 63, and the verified old-diagonal binary start at depth 24. Apply the [hybrid suffix ledger](./gauss-gilbreath-2809-hybrid-suffix-quota-replay.md) to the last 32 drops, with ordinary restarts for the first 96. The exact packed replay certifies **3,981** arbitrary positive synthetic appends, permanently binary by depth **8,972,655**. This leaves **1,801** rows of margin before the old apex at 8,974,456. At the former width 3,952 the hybrid ledger finishes at 8,850,441 rather than 8,972,154.

The original prime-2 wall needs no appended parity reads. On this wider certified range the normalized apex at width 3,981 surprisingly uses just two raw half-gap parities, at 3977 and 3981. Width 3,977 uses one literal gap, and width 3,980 uses one span-four parity, over positions 3977, 3978, 3979, 3980. These are separate readouts, not extra requirements for the original wall.

## Exact replay

Take Littlewood’s C++17 second-anchor program through its `run` function, excluding `main`, and append:

```cpp
vector<int> suffix_run(vector<W> tape,const vector<int>& Q,int cut){
 const int L=Q.size();
 vector<int> P(L+1,0),prev(L,24),out;
 for(int i=0;i<L;i++)P[i+1]=P[i]+Q[i];
 assert(P.back()==8191);
 for(int j=0;j<6000;j++){
  Work w(j);vector<int> next(L,24);
  int t0=24;
  for(int a=0;a<cut;a++){t0=w.finish(tape,j,max(t0,prev[a]),Q[a],N); if(t0>N)return out; next[a]=t0;}
  for(int a=L-1;a>=cut;a--){
    int t=max(prev[a],t0),l=a;
    if(j==0){
      int z=0;
      while(l<L&&t<N){
       z+=(tape[t>>6]>>(t&63))&1;t++;
       while(l<L&&z>=P[l+1]-P[a]){next[l]=max(next[l],t);l++;}
      }
    }else{
      for(auto &z:w.L){fill(z.a.begin(),z.a.end(),0);fill(z.b.begin(),z.b.end(),0);}
      auto &bottom=w.L.front();const auto &top=w.L.back();
      while(l<L&&t<N){
       const int r=t&(w.R-1),bit=(tape[t>>6]>>(t&63))&1;t++;
       if(bit)bottom.a[r]++;else bottom.b[r]++;
       for(size_t k=0;k+1<w.L.size();k++){
         auto &z=w.L[k],&u=w.L[k+1];const int p=r&(z.half-1),q=p+z.half;
         int na=z.a[p]+z.a[q],nb=z.b[p]+z.b[q];
         if(z.free){na=min(na,nb);nb=min(z.a[p]+z.b[q],z.b[p]+z.a[q]);}
         if(na==u.a[p]&&nb==u.b[p])break;u.a[p]=na;u.b[p]=nb;
       }
       int z=w.f?min(top.a[0],top.b[0]):top.a[0];
       while(l<L&&z>=P[l+1]-P[a]){next[l]=max(next[l],t);l++;}
      }
    }
    if(l<L)return out;
  }
  swap(prev,next);out.push_back(prev.back());nextlane(tape,N);
 }
 return out;
}
int main(int argc,char**argv){auto v=source();for(int i=1;i<argc;i++){int k=atoi(argv[i]);vector<int> Q(128,64);Q.back()--;auto z=suffix_run(v,Q,128-k);cout<<k<<" "<<z.size()<<" "<<z.back()<<" "<<z[3951]<<endl;}}

```

Run with `32`; output after the four old contribution lines: `32 3981 8972655 8850441`. The source code checks the actual seed independently using its sieve, integer differences, and corner parity. This is a finite fixed-ancestry theorem; the appends are arbitrary bounded integers, not claimed to be actual consecutive-prime gaps.

## Sixty-four suffix drops: 4,011 appends

Running the same code with `64` gives `64 4011 8973912 8724748`. Thus the stronger verified width is **4,011**, permanently binary at old depth **8,973,912**, with **544** rows left before the old apex. The same code gives 8,724,748 at width 3,952. The separate normalized apex at 4,011 uses just four raw parities: gaps **3977, 3979, 4009, 4011**. Width 4,009 takes two; width 3,977 takes one. These are the exact widest certified widths for budgets 4, 2, 1 in the literal gap-parity model (check the Lucas submask test over widths through 4,011). The original left wall stays at zero reads.
