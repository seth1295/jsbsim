// SPDX-License-Identifier: LGPL-2.1-or-later
#pragma once
#include <array>
#include <cstdint>
#include <memory>
#include <utility>
#include <tuple>

namespace JSBSim::Structural {
using Vec = std::array<double,3>;
using Id = std::uint64_t;
struct Observation {
  Id component;
  Vec pointFRD;              // metres from fixed body datum
  Vec relativeVelocityFRD;   // metres/second
  double wetArea;            // square metres
};
struct Batch {
  static constexpr unsigned capacity=64;
  std::array<Observation,capacity> items{};
  unsigned count=0;
  bool overflow=false;

  // Stable ordering. A component represented by multiple pieces contributes
  // its largest wet patch, with a geometry-based tie break.
  void Add(Observation x) noexcept {
    unsigned i=0;
    while(i<count && items[i].component<x.component)++i;
    if(i<count && items[i].component==x.component) {
      const auto& prev=items[i];
      if(x.wetArea>prev.wetArea || (x.wetArea==prev.wetArea &&
         std::tie(x.pointFRD,x.relativeVelocityFRD)<std::tie(prev.pointFRD,prev.relativeVelocityFRD)))
        items[i]=x;
      return;
    }
    if(count==capacity){overflow=true;return;}
    for(unsigned j=count;j>i;--j)items[j]=items[j-1];
    items[i]=x;
    ++count;
  }
};
struct Provider {
  virtual ~Provider()=default;
  // Only valid during this call. Never retain references or re-enter Run.
  virtual void Commit(Id step,double dt,const Batch& observations) noexcept=0;
  virtual bool IsOpen(Id component) const noexcept=0;
};
class Boundary {
  std::shared_ptr<Provider> provider;
  Batch pending;
  Id sequence=0;
public:
  void Bind(std::shared_ptr<Provider> p) {
    provider=std::move(p);
    ClearStage();
  }
  void ClearStage() noexcept { pending.count=0; pending.overflow=false; }
  const Provider* Current() const noexcept {return provider.get();}
  void Stage(const Batch& b) noexcept {
    pending.overflow=b.overflow;
    pending.count=b.overflow?0:b.count;
    for(unsigned i=0;i<pending.count;++i)pending.items[i]=b.items[i];
  }
  void Finish(bool active,double dt) noexcept {
    if(active && provider)provider->Commit(++sequence,dt,pending);
    ClearStage();
  }
};
}
