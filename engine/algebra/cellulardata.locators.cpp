
/**************************************************************************
 *                                                                        *
 *  Regina - A Normal Surface Theory Calculator                           *
 *  Computational Engine                                                  *
 *                                                                        *
 *  Copyright (c) 1999-2026, Ben Burton                                   *
 *  For further details contact Ben Burton (bab@debian.org).              *
 *                                                                        *
 *  This program is free software: you can redistribute it and/or         *
 *  modify it under the terms of the GNU General Public License as        *
 *  published by the Free Software Foundation, either version 3 of the    *
 *  License, or (at your option) any later version.                       *
 *                                                                        *
 *  As an exception, when this program is distributed through (i) the     *
 *  App Store by Apple Inc.; (ii) the Mac App Store by Apple Inc.; or     * (iii) Google Play by Google Inc., then that store may impose any      *
 *  digital rights management, device limits and/or redistribution        *
 *  restrictions that are required by its terms of service.               *
 *                                                                        *
 *  This program is distributed in the hope that it will be useful, but   *
 *  WITHOUT ANY WARRANTY; without even the implied warranty of            *
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU     *
 *  General Public License for more details.                              *
 *                                                                        *
 *  You should have received a copy of the GNU General Public License     *
 *  along with this program. If not, see <https://www.gnu.org/licenses/>. *
 *                                                                        *
 **************************************************************************/

#include "algebra/cellulardata.h"
#include <tuple>

namespace regina {

//chain complex stuff
CellularData::ChainComplexLocator::ChainComplexLocator(unsigned long newDim, 
    homology_coordinate_system useHcs)
{ dim = newDim; hcs = useHcs; }

CellularData::ChainComplexLocator::ChainComplexLocator(const 
    ChainComplexLocator &cloneMe)
{ dim = cloneMe.dim; hcs = cloneMe.hcs; }

std::strong_ordering CellularData::ChainComplexLocator::operator<=>(
        const ChainComplexLocator& rhs) const {
    return std::tie(dim, hcs) <=>
        std::tie(rhs.dim, rhs.hcs);
}

void CellularData::ChainComplexLocator::writeTextShort(std::ostream& out) const
{
 if (hcs == STD_coord) out<<"Simplicial ";
 if (hcs == STD_BDRY_coord) out<<"Simplicial boundary ";
 if (hcs == STD_REL_BDRY_coord) out<<"Simplicial rel boundary ";
 if (hcs == DUAL_coord) out<<"Dual ";
 if (hcs == DUAL_BDRY_coord) out<<"Dual boundary ";
 if (hcs == DUAL_REL_BDRY_coord) out<<"Dual rel boundary ";
 if (hcs == MIX_coord) out<<"Mixed ";
 if (hcs == MIX_BDRY_coord) out<<"Mixed boundary ";
 if (hcs == MIX_REL_BDRY_coord) out<<"Mixed rel boundary ";
 out<<"dimension "<<dim;
}

void CellularData::ChainComplexLocator::writeTextLong(std::ostream& out) const
{ 
 writeTextShort(out);
}

// chain map stuff
CellularData::ChainMapLocator::ChainMapLocator(
    const ChainComplexLocator &Domain, const ChainComplexLocator &Range) :
 domain(Domain), range(Range) {}

CellularData::ChainMapLocator::ChainMapLocator(
    const ChainMapLocator &cloneMe) :
 domain(cloneMe.domain), range(cloneMe.range) {}

std::strong_ordering CellularData::ChainMapLocator::operator<=>(
        const ChainMapLocator& rhs) const {
    return std::tie(domain, range) <=>
        std::tie(rhs.domain, rhs.range);
}

void CellularData::ChainMapLocator::writeTextShort(std::ostream& out) const
{ //TODO
}

void CellularData::ChainMapLocator::writeTextLong(std::ostream& out) const
{ //TODO
}  

// groupLocator
CellularData::GroupLocator::GroupLocator(
     unsigned long newDim, variance_type newVar,
	 homology_coordinate_system useHcs, unsigned long useCof,
     submanifold_type subMan, std::optional<unsigned long> comp) :
 dim(newDim), var(newVar), hcs(useHcs), cof(useCof), sub_man(subMan),
 component(comp) {}

CellularData::GroupLocator::GroupLocator(const GroupLocator &cloneMe) : 
 dim(cloneMe.dim), var(cloneMe.var), hcs(cloneMe.hcs), cof(cloneMe.cof),
 sub_man(cloneMe.sub_man), component(cloneMe.component) {}

void CellularData::GroupLocator::writeTextShort(std::ostream& out) const
{
if ( (hcs == STD_coord) || (hcs == STD_BDRY_coord) || 
     (hcs == STD_REL_BDRY_coord) ) out<<"(std)"; else
if ( (hcs == DUAL_coord) || (hcs == DUAL_BDRY_coord) || 
     (hcs == DUAL_REL_BDRY_coord) ) out<<"(dual)"; else 
if ( (hcs == MIX_coord) || (hcs == MIX_BDRY_coord) || 
     (hcs == MIX_REL_BDRY_coord) ) out<<"(mix)"; 
out<<"H"<<( var==coVariant ? "_" : "^" )<<dim;
if ( (hcs == STD_BDRY_coord) || (hcs == DUAL_BDRY_coord) || 
     (hcs == MIX_BDRY_coord) ) {
    out<<"(bM";
    if (sub_man == standard_boundary) out<<"_std";
    else if (sub_man == ideal_boundary) out<<"_ideal";
    if (component) out<<"["<<*component<<"]";
    out<<";";
} else 
if ( (hcs == STD_REL_BDRY_coord) || (hcs == DUAL_REL_BDRY_coord) || 
     (hcs == MIX_REL_BDRY_coord) ) out<<"(M,bM;";
else out<<"(M;";
if (cof == 0) out<<"Z)"; else out<<"Z_"<<cof<<")";
}

void CellularData::GroupLocator::writeTextLong(std::ostream& out) const
{ // at present this is the same as writeTextShort
if ( (hcs == STD_coord) || (hcs == STD_BDRY_coord) || 
     (hcs == STD_REL_BDRY_coord) ) out<<"(std)"; else
if ( (hcs == DUAL_coord) || (hcs == DUAL_BDRY_coord) || 
     (hcs == DUAL_REL_BDRY_coord) ) out<<"(dual)"; else 
if ( (hcs == MIX_coord) || (hcs == MIX_BDRY_coord) || 
     (hcs == MIX_REL_BDRY_coord) ) out<<"(mix)"; 
out<<"H"<<( var==coVariant ? "_" : "^" )<<dim;
if ( (hcs == STD_BDRY_coord) || (hcs == DUAL_BDRY_coord) || 
     (hcs == MIX_BDRY_coord) ) {
    out<<"(bM";
    if (sub_man == standard_boundary) out<<"_std";
    else if (sub_man == ideal_boundary) out<<"_ideal";
    if (component) out<<"["<<*component<<"]";
    out<<";";
} else 
if ( (hcs == STD_REL_BDRY_coord) || (hcs == DUAL_REL_BDRY_coord) || 
     (hcs == MIX_REL_BDRY_coord) ) out<<"(M,bM;";
else out<<"(M;";
if (cof == 0) out<<"Z)"; else out<<"Z_"<<cof<<")";
}

std::strong_ordering CellularData::GroupLocator::operator<=>(
        const GroupLocator& rhs) const {
    return std::tie(var, dim, cof, hcs, sub_man, component) <=>
        std::tie(rhs.var, rhs.dim, rhs.cof, rhs.hcs, rhs.sub_man,
            rhs.component);
}

// homLocator
CellularData::HomLocator::HomLocator(
     const GroupLocator &newDomain, const GroupLocator &newRange) : 
  domain( newDomain ), range( newRange ) {}

CellularData::HomLocator::HomLocator(const HomLocator &cloneMe) :
  domain( cloneMe.domain ), range( cloneMe.range ) {}

void CellularData::HomLocator::writeTextShort(std::ostream& out) const
{ out<<"map["; domain.writeTextShort(out); out<<"-->"; 
  range.writeTextShort(out); out<<"]"; }

void CellularData::HomLocator::writeTextLong(std::ostream& out) const
{ out<<"map["; domain.writeTextShort(out); out<<"-->";
  range.writeTextShort(out); out<<"]"; }

std::strong_ordering CellularData::HomLocator::operator<=>(
        const HomLocator& rhs) const {
    return std::tie(domain, range) <=>
        std::tie(rhs.domain, rhs.range);
}

// formLocator
std::strong_ordering CellularData::FormLocator::operator<=>(
        const FormLocator& rhs) const {
    return std::tie(ft, ldomain, rdomain) <=>
        std::tie(rhs.ft, rhs.ldomain, rhs.rdomain);
}

CellularData::FormLocator::FormLocator( 
 form_type FT, const GroupLocator &newLdomain, const GroupLocator &newRdomain) :
 ldomain( newLdomain ), rdomain( newRdomain ), ft(FT)  {}

CellularData::FormLocator::FormLocator( const FormLocator &cloneMe ) :
 ldomain( cloneMe.ldomain ), rdomain( cloneMe.rdomain ), ft(cloneMe.ft)  {}

void CellularData::FormLocator::writeTextShort(std::ostream&) const
{} // TODO

void CellularData::FormLocator::writeTextLong(std::ostream&) const
{} // TODO

// Corner
CellularData::Corner::Corner(unsigned long useSimplex, int useVertex,
        int useFacet) :
    simplex(useSimplex), vertex(useVertex), facet(useFacet) {}

void CellularData::Corner::writeTextShort(std::ostream& out) const
{
 out << "corner " << vertex << " of simplex " << simplex;
 if (facet >= 0)
   out << " in facet " << facet;
}

// groupPresLocator
CellularData::GroupPresLocator::GroupPresLocator(
     submanifold_type ST, unsigned long CI ) :
 sub_man( ST ), component_index( CI ) {}

CellularData::GroupPresLocator::GroupPresLocator(
     homology_coordinate_system useHcs, submanifold_type ST,
     std::optional<unsigned long> comp, std::optional<Corner> useCorner ) :
 sub_man( ST ), component_index( 0 ), hcs( useHcs ), component( comp ),
 corner( useCorner ) {}

CellularData::GroupPresLocator::GroupPresLocator( 
     const GroupPresLocator &cloneMe ) :
 sub_man( cloneMe.sub_man ), component_index( cloneMe.component_index ),
 hcs( cloneMe.hcs ), component( cloneMe.component ),
 corner( cloneMe.corner ) {}

std::strong_ordering CellularData::GroupPresLocator::operator<=>(
        const GroupPresLocator& rhs) const {
    return std::tie(sub_man, component_index, hcs, component, corner) <=>
        std::tie(rhs.sub_man, rhs.component_index, rhs.hcs, rhs.component,
            rhs.corner);
}

void CellularData::GroupPresLocator::writeTextShort(std::ostream& out) const
{
 if (hcs) {
   switch (*hcs) {
     case STD_coord: out << "Simplicial"; break;
     case DUAL_coord: out << "Dual"; break;
     case MIX_coord: out << "Mixed"; break;
     case STD_BDRY_coord: out << "Simplicial boundary"; break;
     case DUAL_BDRY_coord: out << "Dual boundary"; break;
     case MIX_BDRY_coord: out << "Mixed boundary"; break;
     default: out << "Unsupported coordinates"; break;
   }
   out << " Pi1";
   if (sub_man == standard_boundary) out << ", standard boundary";
   else if (sub_man == ideal_boundary) out << ", ideal boundary";
   if (component) out << " component " << *component;
   if (corner) { out << ", "; corner->writeTextShort(out); }
   out << ".";
   return;
 }
 if (sub_man == standard_boundary) out<<"Standard boundary "<<
    component_index<<" component Pi1.";
 else  if (sub_man == ideal_boundary) out<<"Ideal boundary "<<
     component_index<<" component Pi1.";
 else  if (sub_man == whole_manifold) out<<"Whole manifold Pi1.";
 else out<<"Unknown type.";
} 

void CellularData::GroupPresLocator::writeTextLong(std::ostream& out) const
{ writeTextShort(out); } 

// homGroupPresLocator
CellularData::HomGroupPresLocator::HomGroupPresLocator( 
    submanifold_type ST, unsigned long CI ) :
 inclusion_sub_man( ST ), subman_component_index( CI ) {}

CellularData::HomGroupPresLocator::HomGroupPresLocator(
    const GroupPresLocator& dom, const GroupPresLocator& ran ) :
 inclusion_sub_man( whole_manifold ), subman_component_index( 0 ),
 domain( dom ), range( ran ) {}

CellularData::HomGroupPresLocator::HomGroupPresLocator(
     const HomGroupPresLocator &cloneMe ) :
 inclusion_sub_man( cloneMe.inclusion_sub_man ), 
 subman_component_index( cloneMe.subman_component_index ),
 domain( cloneMe.domain ), range( cloneMe.range ) {}

std::strong_ordering CellularData::HomGroupPresLocator::operator<=>(
        const HomGroupPresLocator& rhs) const {
    return std::tie(inclusion_sub_man, subman_component_index, domain,
            range) <=>
        std::tie(rhs.inclusion_sub_man, rhs.subman_component_index,
            rhs.domain, rhs.range);
}

void CellularData::HomGroupPresLocator::writeTextShort(std::ostream& out) const
{
 if (domain && range) {
   out << "Map from [";
   domain->writeTextShort(out);
   out << "] to [";
   range->writeTextShort(out);
   out << "]";
   return;
 }
 if (inclusion_sub_man == ideal_boundary) out<<"Ideal component "<<
     subman_component_index<<" Pi1 inclusion.";
 else if (inclusion_sub_man == standard_boundary) out<<"Standard component "<<
          subman_component_index<<" Pi1 inclusion.";
 else out<<"Unknown type.";
} 

void CellularData::HomGroupPresLocator::writeTextLong(std::ostream& out) const
{ writeTextShort(out); } 

CellularData::coverFacetData::coverFacetData( unsigned long cellN, 
 signed long Sig, const GroupExpression& word )
{  
 cellNo = cellN; 
 sig = Sig; 
 trans.addTermsLast(word);
}

CellularData::coverFacetData::coverFacetData( const coverFacetData& cloneMe )
{
 cellNo = cloneMe.cellNo;
 sig = cloneMe.sig;
 trans.addTermsLast( cloneMe.trans );
}

CellularData::coverFacetData CellularData::coverFacetData::operator=(
     const coverFacetData &rhs)
{
 cellNo = rhs.cellNo;
 sig = rhs.sig; 
 trans.addTermsLast( rhs.trans );
 return (*this);
}

std::string CellularData::coverFacetData::stringValue() const
{ // TODO - update once words implemented...
 std::string retval ( (sig==1) ? std::string("+") : std::string("-") );
 std::stringstream num;
 num << cellNo; 
 retval.append( num.str() );
 return retval;
}


} // namespace regina


