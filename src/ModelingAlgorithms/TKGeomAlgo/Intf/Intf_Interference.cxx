// Created on: 1991-06-24
// Created by: Didier PIFFAULT
// Copyright (c) 1991-1999 Matra Datavision
// Copyright (c) 1999-2014 OPEN CASCADE SAS
//
// This file is part of Open CASCADE Technology software library.
//
// This library is free software; you can redistribute it and/or modify it under
// the terms of the GNU Lesser General Public License version 2.1 as published
// by the Free Software Foundation, with special exception defined in the file
// OCCT_LGPL_EXCEPTION.txt. Consult the file LICENSE_LGPL_21.txt included in OCCT
// distribution for complete text of the license and disclaimer of any warranty.
//
// Alternatively, this file may be used under the terms of Open CASCADE
// commercial license or contractual agreement.

#include <Intf_Interference.hxx>
#include <Intf_SectionLine.hxx>
#include <Intf_SectionPoint.hxx>
#include <Intf_TangentZone.hxx>

#include <Standard_HashUtils.hxx>
#include <array>
#include <unordered_map>
#include <utility>
#include <vector>

namespace
{
// Section points compare the addresses of their two mesh elements.
using Address = std::array<int, 6>;

Address addressOf(const Intf_SectionPoint& point)
{
  Address     addr;
  Intf_PIType a, b;
  double      parameter;
  point.InfoFirst(a, addr[1], addr[2], parameter);
  point.InfoSecond(b, addr[4], addr[5], parameter);
  addr[0] = static_cast<int>(a);
  addr[3] = static_cast<int>(b);
  return addr;
}

struct AddressHash
{
  size_t operator()(const Address& a) const noexcept
  {
    return opencascade::hashBytes(a.data(), static_cast<int>(sizeof(int) * a.size()));
  }
};

int nextIndex(int index, int length)
{
  return index == length ? 1 : index + 1;
}

struct ZoneContact
{
  int  zone     = 0;
  int  before   = 0; // Insert before this boundary point in the existing zone.
  int  incoming = 0; // First matching point in the incoming zone.
  bool edge     = false;
  bool reverse  = false;
};

// Prefer a common edge to a lone point. The order of traversal selects the first
// common edge, or the last common point when no edge is shared.
ZoneContact contactWith(const NCollection_Sequence<Intf_TangentZone>& zones,
                        const Intf_TangentZone&                       incoming)
{
  const int                                                  count = incoming.NumberOfPoints();
  std::unordered_map<Address, std::vector<int>, AddressHash> occurrences;
  // Fresh mesh cells have three or four corners. Only merged zones need an index.
  if (count > 4 && !zones.IsEmpty())
  {
    occurrences.reserve(count);
    for (int j = 1; j <= count; ++j)
      occurrences[addressOf(incoming.GetPoint(j))].push_back(j);
  }

  ZoneContact contact;
  for (int z = 1; z <= zones.Length(); ++z)
  {
    const auto& zone   = zones(z);
    const int   length = zone.NumberOfPoints();
    for (int i = 1; i <= length; ++i)
    {
      const auto& point = zone.GetPoint(i);
      const auto  match = [&](int j) {
        const auto& adjacent = incoming.GetPoint(nextIndex(j, count));
        const int   previous = i == 1 ? length : i - 1;
        const int   next     = nextIndex(i, length);
        const bool  against  = zone.GetPoint(previous).IsEqual(adjacent);
        const bool  along    = !against && zone.GetPoint(next).IsEqual(adjacent);
        contact              = {z, along ? next : i, j, against || along, along};
        return contact.edge;
      };
      if (occurrences.empty())
      {
        for (int j = 1; j <= count; ++j)
          if (point.IsEqual(incoming.GetPoint(j)) && match(j))
            return contact;
      }
      else
      {
        const auto found = occurrences.find(addressOf(point));
        if (found != occurrences.end())
          for (int j : found->second)
            if (match(j))
              return contact;
      }
    }
  }
  return contact;
}
} // namespace

//=======================================================================
// function : Intf_Interference
// purpose  : Initialize for a deferred interference.
//=======================================================================
Intf_Interference::Intf_Interference(const bool Self)
    : SelfIntf(Self),
      Tolerance(0.0)
{
}

//=======================================================================
// function : SelfInterference
// purpose  : Reset interference before perform with a new...
//=======================================================================

void Intf_Interference::SelfInterference(const bool Self)
{
  SelfIntf = Self;
  mySPoins.Clear();
  mySLines.Clear();
  myTZones.Clear();
}

//=======================================================================
// function : Insert
// purpose  : Insert a tangent zone in the list of the interference
//=======================================================================

bool Intf_Interference::Insert(const Intf_TangentZone& LaZone)
{
  const Intf_TangentZone* incoming = &LaZone;
  Intf_TangentZone        merged;
  for (;;)
  {
    const ZoneContact contact = contactWith(myTZones, *incoming);
    if (contact.zone == 0)
    {
      if (incoming == &LaZone)
        return false;
      myTZones.Append(std::move(merged));
      return true;
    }

    // At a shared edge, splice just the remaining arc. At a shared point, walk
    // the entire incoming loop and return to the contact before resuming this one.
    auto&     zone   = myTZones(contact.zone);
    const int count  = incoming->NumberOfPoints();
    const int extra  = contact.edge ? count - 2 : count + 1;
    int       source = contact.incoming, before = contact.before;
    if (contact.edge)
      source = nextIndex(nextIndex(source, count), count);
    for (int i = 0; i < extra; ++i)
    {
      zone.InsertBefore(before, incoming->GetPoint(source));
      source = nextIndex(source, count);
      if (!contact.reverse)
        ++before;
    }
    // A union may touch further zones. Keep their sequence order as each is joined.
    merged = std::move(zone);
    myTZones.Remove(contact.zone);
    incoming = &merged;
  }
}

//=================================================================================================

void Intf_Interference::Insert(const Intf_SectionPoint& pdeb, const Intf_SectionPoint& pfin)
{
  bool              Inserted = false;
  int               TheLS    = 0;
  bool              Begin    = false;
  Intf_SectionPoint TheBout(pfin);
  int               ils, nd, nf;

  for (ils = 1; ils <= mySLines.Length(); ils++)
  {
    Intf_SectionLine& SL = mySLines(ils);
    nd                   = SL.IsEnd(pdeb);
    nf                   = SL.IsEnd(pfin);
    if (nd == 1)
    {
      if (nf > 1)
      {
        SL.Close();
      }
      Inserted = true;
      TheLS    = ils;
      Begin    = true;
      break;
    }
    else if (nd > 1)
    {
      if (nf == 1)
      {
        SL.Close();
      }
      Inserted = true;
      TheLS    = ils;
      Begin    = false;
      break;
    }
    else if (nf == 1)
    {
      Inserted = true;
      TheLS    = ils;
      Begin    = true;
      TheBout  = pdeb;
      break;
    }
    else if (nf > 1)
    {
      Inserted = true;
      TheLS    = ils;
      Begin    = false;
      TheBout  = pdeb;
      break;
    }
  }

  if (!Inserted)
  {
    Intf_SectionLine LaLS;
    LaLS.Append(pdeb);
    LaLS.Append(pfin);
    mySLines.Append(LaLS);
  }
  else
  {
    nd = 0;
    for (ils = 1; ils <= mySLines.Length(); ils++)
    {
      if (ils != TheLS)
      {
        nd = mySLines(ils).IsEnd(TheBout);
        if (nd == 1)
        {
          if (Begin)
          {
            mySLines(TheLS).Reverse();
          }
          mySLines(ils).Prepend(mySLines(TheLS));
          break;
        }
        else if (nd > 1)
        {
          if (!Begin)
          {
            mySLines(TheLS).Reverse();
          }
          mySLines(ils).Append(mySLines(TheLS));
          break;
        }
      }
    }
    if (nd > 0)
    {
      mySLines.Remove(TheLS);
    }
    else
    {
      if (Begin)
      {
        mySLines(TheLS).Prepend(TheBout);
      }
      else
      {
        mySLines(TheLS).Append(TheBout);
      }
    }
  }
}

//----------------------------------------------------
//
//----------------------------------------------------
bool Intf_Interference::Contains(const Intf_SectionPoint& LePnt) const
{
  //-- LePnt.Dump(0);
  for (int l = 1; l <= mySLines.Length(); l++)
  {
    if (mySLines(l).Contains(LePnt))
    {
      return true;
    }
  }
  for (int t = 1; t <= myTZones.Length(); t++)
  {
    //-- myTZones(t).Dump(2);
    if (myTZones(t).Contains(LePnt))
    {
      return true;
    }
  }
  return false;
}

//----------------------------------------------------
//
//----------------------------------------------------
void Intf_Interference::Dump() const
{
  std::cout << "Mes SectionPoint :" << '\n';
  for (int p = 1; p <= mySPoins.Length(); p++)
  {
    mySPoins(p).Dump(2);
  }
  std::cout << "Mes SectionLine :" << '\n';
  for (int l = 1; l <= mySLines.Length(); l++)
  {
    mySLines(l).Dump(2);
  }
  std::cout << "Mes TangentZone :" << '\n';
  for (int t = 1; t <= myTZones.Length(); t++)
  {
    myTZones(t).Dump(2);
  }
}
