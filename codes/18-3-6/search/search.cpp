// Search for the [[18,3,6]] code A by gluing an 8-qubit and a 10-qubit local code.
// Usage: search DIR FIRST LAST FRAMES NODES [SALT] [TARGETS]
// DIR holds LEFT_COSTS.bin, RIGHT_COSTS.bin and TARGET_QUOTIENT_AUTS.bin.
// On success it writes DIR/HIT.json (the quotient map) and DIR/PHYSICAL_HIT_CONTEXT.json.
#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <climits>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <string>
#include <tuple>
#include <vector>
using namespace std;
struct Basis{int b[40]{},labels[40]{};bool add(int x,int lab=0){while(x){int k=31-__builtin_clz(x);if(b[k]){x^=b[k];lab^=labels[k];}else{b[k]=x;labels[k]=lab;return true;}}return false;}int coords(int x)const{int z=0;while(x){int k=31-__builtin_clz(x);assert(b[k]);x^=b[k];z^=labels[k];}return z;}};
inline uint32_t get32(istream&f){uint32_t x;f.read(reinterpret_cast<char*>(&x),4);assert(f);return x;}
inline void json_vec(ostream&o,const vector<int>&v){o<<"[";for(int i=0;i<(int)v.size();i++)o<<(i?",":"")<<v[i];o<<"]";}
using U=uint64_t;using Mask=array<U,4>;
// The saved run used GCC's std::shuffle. This copy of it (libstdc++, GCC 11
// and later) gives the same search order with any compiler.
static uint32_t below(mt19937&g,uint32_t range){
    uint64_t product=uint64_t(g())*range;uint32_t low=uint32_t(product);
    if(low<range){uint32_t threshold=uint32_t(-range)%range;
        while(low<threshold){product=uint64_t(g())*range;low=uint32_t(product);}}
    return uint32_t(product>>32);
}
template<class T>static void gcc_shuffle(vector<T>&v,mt19937&g){
    uint64_t n=v.size();if(n<2)return;
    if(UINT64_C(0xffffffff)/n>=n){
        size_t i=1;
        if(n%2==0){swap(v[i],v[below(g,2)]);++i;}
        while(i!=n){uint64_t a=i+1,b=i+2;uint32_t x=below(g,uint32_t(a*b));swap(v[i],v[x/b]);++i;swap(v[i],v[x%b]);++i;}
        return;
    }
    for(size_t i=1;i<n;++i)swap(v[i],v[below(g,uint32_t(i+1))]);
}

int sp(int a,int b){return __builtin_parity((a&85)&((b&170)>>1))^__builtin_parity((b&85)&((a&170)>>1));}
bool nonempty(const Mask&a){return a[0]||a[1]||a[2]||a[3];}bool has(const Mask&a,int q){return a[q>>6]>>(q&63)&1;}
U xp(U v,int q){if(q&1)v=((v&0x5555555555555555ULL)<<1)|((v>>1)&0x5555555555555555ULL);if(q&2)v=((v&0x3333333333333333ULL)<<2)|((v>>2)&0x3333333333333333ULL);if(q&4)v=((v&0x0f0f0f0f0f0f0f0fULL)<<4)|((v>>4)&0x0f0f0f0f0f0f0f0fULL);if(q&8)v=((v&0x00ff00ff00ff00ffULL)<<8)|((v>>8)&0x00ff00ff00ff00ffULL);if(q&16)v=((v&0x0000ffff0000ffffULL)<<16)|((v>>16)&0x0000ffff0000ffffULL);if(q&32)v=(v<<32)|(v>>32);return v;}
Mask shift(const Mask&a,int q){Mask b;for(int k=0;k<4;k++)b[k^(q>>6)]=xp(a[k],q&63);return b;}
struct GLocal{int id,n,s;vector<int>C,Q;array<uint8_t,1024>cost;};
GLocal read(istream&f,int n,int k,int s){GLocal o;o.id=get32(f);o.n=n;o.s=s;o.C.resize(k);o.Q.resize(10);for(int&v:o.C)v=get32(f);for(int&v:o.Q)v=get32(f);f.read((char*)o.cost.data(),1024);assert(f);return o;}
void json(ostream&f,const GLocal&o){f<<"{\"id\":"<<o.id<<",\"n\":"<<o.n<<",\"s\":"<<o.s<<",\"C\":";json_vec(f,o.C);f<<",\"Q\":";json_vec(f,o.Q);f<<",\"cost\":";json_vec(f,vector<int>(o.cost.begin(),o.cost.end()));f<<"}";}
vector<int>L(1024),R(1024),frameCols,sourceCols,sourceSpan,sourceInverse;vector<array<int,4>>GL;long nodes,full;int input,budgetNodes=256,budgetFrames=32;bool hit=false,truncated=false;mt19937 rng;string directory;
void emit(const vector<int>&im,int q1,int q2,const array<int,4>&rt){vector<int>q{0,q1,q2,q1^q2},map;vector<char>seen(1024);for(int v=0;v<1024;v++){int w=im[v&255]^q[v>>8]^(rt[v>>8]<<8);assert(!seen[w]);seen[w]=1;if(v)assert(L[v]+R[w]>=6);map.push_back(w);}for(int i=0;i<8;i++)for(int j=0;j<8;j++)assert(sp(im[1<<i],im[1<<j])==sp(1<<i,1<<j));vector<int>inverseMap(1024);for(int v=0;v<1024;v++)inverseMap[map[v]]=v;map=std::move(inverseMap);ofstream o(directory+"/HIT.json");o<<"{\"input\":"<<input<<",\"map\":";json_vec(o,map);o<<"}\n";hit=true;cout<<"HIT "<<input<<endl;}

long visitedCandidates=0;
using AutMap=array<uint16_t,1024>;
map<int,vector<AutMap>> targetGroups;
const vector<AutMap>* activeGroup=nullptr;
long rawRootAssignments=0,orbitMass=0,skippedRoots=0;int workingPos,workingLeft;ofstream rootLog;set<tuple<int,int,int>> completedRoots;
vector<pair<int,int>> rootOrbitCounts;
struct FixedRoot{array<int,4>rt;array<int,4>q;};
FixedRoot activeRoot;uint8_t allowedImage[256][256];long fixedNodes=0,rootAssignments=0,emptyRoots=0;
Mask imageMasks[256],pairMasks[256][2],rootThresholds[4][7][256];
Mask candidates(int depth,const vector<int>&im){
 int m=im.size();Mask cand{~0ULL,~0ULL,~0ULL,~0ULL};
 for(int i=0;i<depth;i++)for(int k=0;k<4;k++)cand[k]&=pairMasks[frameCols[i]][sp(sourceCols[depth],sourceCols[i])][k];
 for(int v:im)cand[v>>6]&=~(1ULL<<(v&63));
 for(int u=0;u<m;u++){auto shifted=shift(imageMasks[sourceSpan[u+m]],im[u]);for(int k=0;k<4;k++)cand[k]&=shifted[k];if(!nonempty(cand))break;}
 return cand;
}
vector<int> greedyCols;
Mask dynamic_candidates(int a,const vector<int>&im){Mask cand{~1ULL,~0ULL,~0ULL,~0ULL};for(int j=0;j<(int)sourceCols.size();j++)for(int k=0;k<4;k++)cand[k]&=pairMasks[frameCols[j]][sp(a,sourceCols[j])][k];for(int u=0;u<(int)im.size();u++){auto z=shift(imageMasks[a^sourceSpan[u]],im[u]);for(int k=0;k<4;k++)cand[k]&=z[k];if(!nonempty(cand))break;}for(int v:im)cand[v>>6]&=~(1ULL<<(v&63));return cand;}
void fixed_dfs(int depth,const vector<int>&im){if(hit)return;if(fixedNodes>=budgetNodes){truncated=true;return;}fixedNodes++;nodes++;if(depth==8){vector<int>orig(256);for(int u=0;u<256;u++)orig[sourceSpan[u]]=im[u];full++;emit(orig,activeRoot.q[1],activeRoot.q[2],activeRoot.rt);return;}
 int m=im.size(),best=-1,bestCount=257;Mask bestMask{};bool inside[256]{};for(int u:sourceSpan)inside[u]=true;
 for(int a:greedyCols)if(!inside[a]){auto cm=dynamic_candidates(a,im);int n=0;for(U w:cm)n+=__builtin_popcountll(w);if(!n)return;if(n<bestCount){best=a;bestCount=n;bestMask=cm;}}
 assert(best>0);vector<int>cand;for(int k=0;k<4;k++){U w=bestMask[k];while(w){cand.push_back(64*k+__builtin_ctzll(w));w&=w-1;}}gcc_shuffle(cand,rng);
 for(int p:cand){visitedCandidates++;vector<int>next=im;for(int v:im)next.push_back(v^p);sourceCols.push_back(best);for(int u=0;u<m;u++)sourceSpan.push_back(sourceSpan[u]^best);frameCols.push_back(p);fixed_dfs(depth+1,next);frameCols.pop_back();sourceCols.pop_back();sourceSpan.resize(m);if(hit)return;if(fixedNodes>=budgetNodes){truncated=true;return;}}
}
void prepare_root_thresholds(){for(int t=0;t<4;t++)for(int need=0;need<=6;need++){Mask base{};for(int v=0;v<256;v++)if(R[(t<<8)+v]>=need)base[v>>6]|=1ULL<<(v&63);for(int q=0;q<256;q++)rootThresholds[t][need][q]=shift(base,q);}}
vector<FixedRoot> reduce_roots(const vector<FixedRoot>&raw){
 rawRootAssignments+=raw.size();
 if(!activeGroup){orbitMass+=raw.size();return raw;}
 vector<uint8_t> eligible(1<<20),seen(1<<20);vector<FixedRoot>roots;
 for(const auto&r:raw)eligible[(((r.rt[1]<<8)^r.q[1])<<10)|((r.rt[2]<<8)^r.q[2])]=1;
 long mass=0;
 for(const auto&r:raw){int a=(r.rt[1]<<8)^r.q[1],b=(r.rt[2]<<8)^r.q[2],code=(a<<10)|b;if(seen[code])continue;
  int size=0;for(const auto&g:*activeGroup){int x=g[a],y=g[b],key=(x<<10)|y;assert(eligible[key]);if(!seen[key]){seen[key]=1;size++;}}
  assert(size>0&&activeGroup->size()%size==0);mass+=size;roots.push_back(r);
 }
 assert(mass==(long)raw.size());orbitMass+=mass;rootOrbitCounts.push_back({raw.size(),roots.size()});return roots;
}
void fixed_root_search(){prepare_root_thresholds();vector<FixedRoot>roots;for(auto rt:GL)for(int a=0;a<256;a++)if(L[256]+R[(rt[1]<<8)+a]>=6)for(int b=0;b<256;b++)if(L[512]+R[(rt[2]<<8)+b]>=6&&L[768]+R[(rt[3]<<8)+(a^b)]>=6)roots.push_back({rt,{0,a,b,a^b}});roots=reduce_roots(roots);gcc_shuffle(roots,rng);rootAssignments+=roots.size();vector<int>rowOrder(255);iota(rowOrder.begin(),rowOrder.end(),1);vector<array<int,3>>rowKey(256);for(int u=1;u<256;u++){int low=9,sum=0;for(int t=0;t<4;t++){low=min(low,L[(t<<8)+u]);sum+=L[(t<<8)+u];}rowKey[u]={low,sum,u};}sort(rowOrder.begin(),rowOrder.end(),[&](int a,int b){return rowKey[a]<rowKey[b];});for(const auto&root:roots){int rootcode=(((root.rt[1]<<8)^root.q[1])<<10)|((root.rt[2]<<8)^root.q[2]);if(completedRoots.count({workingPos,workingLeft,rootcode})){skippedRoots++;continue;}activeRoot=root;int domain[256]{};bool possible=true;for(int u:rowOrder){Mask mask{~1ULL,~0ULL,~0ULL,~0ULL};for(int t=0;t<4;t++){int need=max(0,6-L[(t<<8)+u]);for(int k=0;k<4;k++)mask[k]&=rootThresholds[root.rt[t]][need][root.q[t]][k];}imageMasks[u]=mask;for(U w:mask)domain[u]+=__builtin_popcountll(w);if(!domain[u]){possible=false;break;}}if(!possible){emptyRoots++;if(rootLog){rootLog<<workingPos<<" "<<workingLeft<<" "<<rootcode<<" 0 0 1\n";rootLog.flush();}continue;}sourceCols.clear();sourceSpan={0};Basis sb;while(sourceCols.size()<8){int best=-1,bestscore=INT_MAX;bool covered[256]{};for(int u:sourceSpan)covered[u]=true;for(int v=1;v<256;v++)if(!covered[v]){int score=0;for(int u:sourceSpan){score+=domain[u^v];covered[u^v]=true;}if(score<bestscore){best=v;bestscore=score;}}assert(best>0);sb.add(best);sourceCols.push_back(best);int size=sourceSpan.size();for(int i=0;i<size;i++)sourceSpan.push_back(sourceSpan[i]^best);}greedyCols=sourceCols;sourceCols.clear();sourceSpan={0};frameCols.clear();fixedNodes=0;bool priorTrunc=truncated;truncated=false;fixed_dfs(0,vector<int>{0});if(rootLog){rootLog<<workingPos<<" "<<workingLeft<<" "<<rootcode<<" "<<fixedNodes<<" "<<truncated<<" 0\n";rootLog.flush();}truncated|=priorTrunc;if(hit)return;}}

int main(int argc,char**argv){assert(argc>=6);directory=argv[1];int first=atoi(argv[2]),last=atoi(argv[3]);budgetFrames=atoi(argv[4]);budgetNodes=atoi(argv[5]);int salt=argc>6?atoi(argv[6]):0;set<pair<int,int>>targets;if(argc>7){ifstream tf(argv[7]);assert(tf);int p,l;while(tf>>p>>l)targets.insert({p,l});assert(!targets.empty());}string tag=to_string(first)+"_"+to_string(last)+"_f"+to_string(budgetFrames)+"_n"+to_string(budgetNodes)+"_s"+to_string(salt);ifstream lf(directory+"/LEFT_COSTS.bin",ios::binary),rf(directory+"/RIGHT_COSTS.bin",ios::binary);assert(lf&&rf);char magic[8];lf.read(magic,8);assert(string(magic,8)=="A2LEFT01");rootLog.open(directory+"/ROOTS_"+tag+".txt");assert(rootLog);if(argc>8){ifstream prev(argv[8]);assert(prev);int pos,l,code,cap,empty;long nn;while(prev>>pos>>l>>code>>nn>>cap>>empty)if(!cap)completedRoots.insert({pos,l,code});}
int nl=get32(lf);ifstream af(directory+"/TARGET_QUOTIENT_AUTS.bin",ios::binary);assert(af);char amagic[8];af.read(amagic,8);assert(string(amagic,8)=="QTAUT001");int ng=get32(af);for(int j=0;j<ng;j++){int id=get32(af),num=get32(af);auto&group=targetGroups[id];group.resize(num);for(auto&g:group){af.read((char*)g.data(),2048);assert(af);}}assert(nl>0);vector<GLocal>left;for(int i=0;i<nl;i++)left.push_back(read(lf,8,4,2));map<int,vector<int>>leftSourceCols,leftSourceSpan;for(const auto&l:left){L.assign(l.cost.begin(),l.cost.end());sourceCols.clear();sourceSpan={0};Basis sb;while(sourceCols.size()<8){int best=-1,bestscore=INT_MAX;for(int v=1;v<256;v++){Basis b=sb;if(!b.add(v))continue;int score=0;for(int u:sourceSpan)score+=L[u^v];if(score<bestscore){best=v;bestscore=score;}}assert(best>0);sb.add(best);sourceCols.push_back(best);int size=sourceSpan.size();for(int i=0;i<size;i++)sourceSpan.push_back(sourceSpan[i]^best);}leftSourceCols[l.id]=sourceCols;leftSourceSpan[l.id]=sourceSpan;}rf.read(magic,8);assert(string(magic,8)=="A2GRAM21");int nr=get32(rf);last=min(last,nr);rf.seekg(12LL+1096LL*first);for(int a=0;a<256;a++)for(int b=0;b<256;b++)pairMasks[a][sp(a,b)][b>>6]|=1ULL<<(b&63);for(int a=1;a<4;a++)for(int b=1;b<4;b++)if(a!=b)GL.push_back({0,a,b,a^b});assert(GL.size()==6);ofstream log(directory+"/COVERAGE_"+tag+".tsv");log<<"position\tright_class\tleft_class\tnodes\tfull_affine_feasible_frames\tbounded\thit\n";auto started=chrono::steady_clock::now();long pairs=0,totalNodes=0,totalFrames=0,zeroFrames=0,exhausted=0,initialExcluded=0;for(int pos=first;pos<last;pos++){auto right=read(rf,10,7,3);R.assign(right.cost.begin(),right.cost.end());for(auto&l:left){if(argc>7&&!targets.count({pos,l.id}))continue;input=right.id*nl+l.id;L.assign(right.cost.begin(),right.cost.end());R.assign(l.cost.begin(),l.cost.end());rng.seed(202611102U+input*2654435761U+salt*123456789U);sourceCols=leftSourceCols.at(l.id);sourceSpan=leftSourceSpan.at(l.id);workingPos=pos;workingLeft=l.id;activeGroup=&targetGroups.at(l.id);long oldraw=rawRootAssignments,oldreps=rootAssignments;nodes=full=0;frameCols.clear();truncated=false;fixed_root_search();exhausted+=(!hit&&!truncated);initialExcluded+=(nodes==0&&!hit);pairs++;totalNodes+=nodes;totalFrames+=full;zeroFrames+=(full==0);log<<pos<<'\t'<<right.id<<'\t'<<l.id<<'\t'<<nodes<<'\t'<<full<<"\t"<<truncated<<"\t"<<hit<<'\n';log.flush();cout<<"PAIR_DONE position "<<pos<<" left "<<l.id<<" nodes "<<nodes<<" raw_roots "<<(rawRootAssignments-oldraw)<<" root_orbits "<<(rootAssignments-oldreps)<<" capped "<<truncated<<" hit "<<hit<<endl;if(hit){ofstream ctx(directory+"/PHYSICAL_HIT_CONTEXT.json");ctx<<"{\"left\":";json(ctx,l);ctx<<",\"right\":";json(ctx,right);ctx<<"}\n";log.flush();return 0;}}if((pos+1)%1000==0||pos+1==last){log.flush();cout<<"COVERED "<<pos+1<<" pairs "<<pairs<<" nodes "<<totalNodes<<" frames "<<totalFrames<<" zero "<<zeroFrames<<" exhausted_pairs "<<exhausted<<" initially_excluded "<<initialExcluded<<" root_assignments "<<rootAssignments<<" empty_roots "<<emptyRoots<<" candidate_edges "<<visitedCandidates<<" seconds "<<chrono::duration<double>(chrono::steady_clock::now()-started).count()<<endl;}}
ofstream summary(directory+"/SUMMARY_"+tag+".json");summary<<"{\"first_position\":"<<first<<",\"last_position_exclusive\":"<<last<<",\"pairs\":"<<pairs<<",\"nodes\":"<<totalNodes<<",\"full_frames\":"<<totalFrames<<",\"zero_full_pairs\":"<<zeroFrames<<",\"exhaustive_no_hit_pairs\":"<<exhausted<<",\"initially_excluded_pairs\":"<<initialExcluded<<",\"frame_budget\":"<<budgetFrames<<",\"per_root_node_budget\":"<<budgetNodes<<",\"seconds\":"<<chrono::duration<double>(chrono::steady_clock::now()-started).count()<<",\"raw_root_assignments\":"<<rawRootAssignments<<",\"root_orbits\":"<<rootAssignments<<",\"root_orbit_mass\":"<<orbitMass<<",\"skipped_proven_roots\":"<<skippedRoots<<",\"hit\":false,\"bounded\":true}\n";}
