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
  if (myTZones.Length() <= 0)
  {
    return false;
  }
  int  lzin     = 0;                       // Index in the list of the zone of interest.
  int  lunp     = 0;                       // Index of the 1st stop point in this zone.
  int  lotp     = 0;                       // Index of the 2nd stop point in this zone.
  int  lunl     = 0;                       // Index of the 1st point of the new zone.
  int  lotl     = 0;                       // Index of the 2nd point of the new zone.
  bool same     = false;                   // Search direction of the stop of the new zone.
  bool Inserted = true;                    // Has the insertion succeeded ?
  int  nplz     = LaZone.NumberOfPoints(); // in the new zone

  // Most fresh zones are triangles. Merged zones can contain thousands of points.
  // Retain their boundary order, including repeated addresses at a point contact.
  std::unordered_map<Address, std::vector<int>, AddressHash> occurrences;
  if (nplz > 4)
  {
    occurrences.reserve(nplz);
    for (int j = 1; j <= nplz; ++j)
      occurrences[addressOf(LaZone.GetPoint(j))].push_back(j);
  }

  for (int iz = 1; iz <= myTZones.Length() && lotp == 0; ++iz)
  {
    const Intf_TangentZone& zone = myTZones(iz);
    const int               npcz = zone.NumberOfPoints();
    for (int i = 1; i <= npcz && lotp == 0; ++i)
    {
      const auto& point = zone.GetPoint(i);
      const auto  match = [&](int j) {
        lzin                 = iz;
        lunp                 = i;
        lunl                 = j;
        const int   next     = j == nplz ? 1 : j + 1;
        const auto& endpoint = LaZone.GetPoint(next);
        const int   before   = i == 1 ? npcz : i - 1;
        const int   after    = i == npcz ? 1 : i + 1;
        if (zone.GetPoint(before).IsEqual(endpoint))
        {
          lunp = before;
          lotp = i;
          lotl = next;
          same = false;
        }
        else if (zone.GetPoint(after).IsEqual(endpoint))
        {
          lotp = after;
          lotl = next;
          same = true;
        }
        return lotp != 0;
      };
      if (occurrences.empty())
      {
        for (int j = 1; j <= nplz; ++j)
          if (point.IsEqual(LaZone.GetPoint(j)) && match(j))
            break;
      }
      else
      {
        const auto found = occurrences.find(addressOf(point));
        if (found != occurrences.end())
          for (int j : found->second)
            if (match(j))
              break;
      }
    }
  }

  int Ilc;
  if (lotp != 0)
  {
    for (Ilc = lotl + 1; (((Ilc - 1) % nplz) + 1) != lunl; Ilc++)
    {
      myTZones(lzin).InsertBefore(lotp, LaZone.GetPoint(((Ilc - 1) % nplz) + 1));
      if (!same)
      {
        lotp++;
      }
    }
  }

  else if (lunp > 0)
  {
    bool loop = false;
    for (Ilc = lunl;; Ilc++)
    {
      myTZones(lzin).InsertBefore(lunp, LaZone.GetPoint((((Ilc - 1) % nplz) + 1)));
      lunp++;
      if (loop && (((Ilc - 1) % nplz) + 1) == lunl)
      {
        break;
      }
      loop = true;
    }
  }

  else
  {
    Inserted = false;
  }

  if (Inserted)
  {
    Intf_TangentZone theNew = std::move(myTZones(lzin));
    myTZones.Remove(lzin);
    if (!Insert(theNew))
    {
      myTZones.Append(std::move(theNew));
    }
  }
  return Inserted;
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
