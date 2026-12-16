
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
 *  App Store by Apple Inc.; (ii) the Mac App Store by Apple Inc.; or     *
 *  (iii) Google Play by Google Inc., then that store may impose any      *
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

/*! \file maths/sparsegrid.h
 *  \brief An object for storing a sparse n_1xn_2x...xn_k-array of data
 *         from a templated class T.  
 */

#ifndef __REGINA_SPARSEGRID_H
#ifndef __DOXYGEN
#define __REGINA_SPARSEGRID_H
#endif

#include <compare>
#include <iostream>
#include <map>
#include <vector>
#include "regina-core.h"

namespace regina {

/**
 * Describes an arbitrary k-tuple of elements of type \a T, for use as
 * an index into a SparseGrid.
 *
 * Multi-indices are ordered lexicographically.
 *
 * This class implements C++ move semantics and adheres to the C++ Swappable
 * requirement.  It is designed to avoid deep copies wherever possible,
 * even when passing or returning objects by value.
 *
 * \tparam T the type of each coordinate.  This must be default
 * constructible, copyable, totally ordered, and writable to an output stream.
 *
 * \ingroup maths
 */
template <typename T>
class MultiIndex {
    private:
        std::vector<T> data_;
            /**< The individual coordinates. */

    public:
        /**
         * Creates a k-tuple whose coordinates are all initialised to zero.
         *
         * \param dim the number of coordinates k.
         */
        explicit MultiIndex(size_t dim) : data_(dim, T(0)) {}
        /**
         * Creates the pair (\a i1, \a i2).
         */
        MultiIndex(const T& i1, const T& i2) : data_{ i1, i2 } {}
        /**
         * Creates the triple (\a i1, \a i2, \a i3).
         */
        MultiIndex(const T& i1, const T& i2, const T& i3) :
            data_{ i1, i2, i3 } {}
        /**
         * Creates a new copy of the given multi-index.
         */
        MultiIndex(const MultiIndex&) = default;
        /**
         * Moves the given multi-index into this new multi-index.
         */
        MultiIndex(MultiIndex&&) noexcept = default;
        /**
         * Sets this to be a copy of the given multi-index.
         */
        MultiIndex& operator = (const MultiIndex&) = default;
        /**
         * Moves the given multi-index into this multi-index.
         */
        MultiIndex& operator = (MultiIndex&&) noexcept = default;

        /**
         * Gives read-write access to the given coordinate.
         *
         * \param index the coordinate to access; this must be between 0
         * and dim()-1 inclusive.
         */
        T& operator [] (size_t index) { return data_[index]; }
        /**
         * Gives read-only access to the given coordinate.
         *
         * \param index the coordinate to access; this must be between 0
         * and dim()-1 inclusive.
         */
        const T& operator [] (size_t index) const { return data_[index]; }
        /**
         * Gives read-only access to the given coordinate.
         *
         * This is identical to the const bracket operator.
         *
         * \param index the coordinate to access; this must be between 0
         * and dim()-1 inclusive.
         */
        const T& entry(size_t index) const { return data_[index]; }
        /**
         * Returns the number of coordinates k.
         */
        size_t dim() const { return data_.size(); }

        /**
         * Determines whether this and the given multi-index are identical.
         */
        bool operator == (const MultiIndex&) const = default;
        /**
         * Compares this and the given multi-index lexicographically.
         */
        auto operator <=> (const MultiIndex& rhs) const {
            return data_ <=> rhs.data_;
        }

        /**
         * Swaps the contents of this and the given multi-index.
         */
        void swap(MultiIndex& other) noexcept { data_.swap(other.data_); }

        /**
         * Writes this multi-index as a comma-separated list of coordinates.
         */
        void writeTextShort(std::ostream& out) const {
            for (size_t i = 0; i < data_.size(); ++i) {
                if (i != 0)
                    out << ',';
                out << data_[i];
            }
        }
};

/**
 * Swaps the contents of the given multi-indices.
 *
 * \ingroup maths
 */
template <typename T>
void swap(MultiIndex<T>& a, MultiIndex<T>& b) noexcept {
    a.swap(b);
}

/**
 * A sparse k-dimensional array of objects of type \a T, indexed by
 * k-tuples of non-negative integers.  Only those entries that have been
 * explicitly set are stored.
 *
 * This class implements C++ move semantics and adheres to the C++ Swappable
 * requirement.
 *
 * \tparam T the type of each entry.  This must be copyable.
 *
 * \ingroup maths
 */
template <typename T>
class SparseGrid {
    public:
        using Index = MultiIndex<unsigned long>;
            /**< The type used to index entries in this grid. */
        using Storage = std::map<Index, T>;
            /**< The type used to store the non-empty entries of this grid. */

    protected:
        size_t dim_;
            /**< The number of coordinates k in each index. */
        Storage grid_;
            /**< The entries that have been set. */

    public:
        /**
         * Creates an empty grid whose indices are k-tuples.
         *
         * \param dim the number of coordinates k in each index.
         */
        explicit SparseGrid(size_t dim) : dim_(dim) {}
        /**
         * Creates a new copy of the given grid.
         */
        SparseGrid(const SparseGrid&) = default;
        /**
         * Moves the given grid into this new grid.
         */
        SparseGrid(SparseGrid&&) noexcept = default;
        /**
         * Sets this to be a copy of the given grid.
         */
        SparseGrid& operator = (const SparseGrid&) = default;
        /**
         * Moves the given grid into this grid.
         */
        SparseGrid& operator = (SparseGrid&&) noexcept = default;

        /**
         * Returns the number of coordinates k in each index.
         */
        size_t dim() const { return dim_; }
        /**
         * Returns all non-empty entries of this grid, keyed by index.
         */
        const Storage& grid() const { return grid_; }
        /**
         * Sets the entry at the given index, overwriting any value that
         * was there before.
         */
        void setEntry(const Index& index, const T& value) {
            grid_.insert_or_assign(index, value);
        }
        /**
         * Returns the entry at the given index, or \c null if no entry
         * has been set at this index.
         */
        const T* entry(const Index& index) const {
            auto pos = grid_.find(index);
            return (pos == grid_.end() ? nullptr : std::addressof(pos->second));
        }

        /**
         * Swaps the contents of this and the given grid.
         */
        void swap(SparseGrid& other) noexcept {
            std::swap(dim_, other.dim_);
            grid_.swap(other.grid_);
        }

        /**
         * Writes a short text representation of this grid.
         * Each entry must offer a str() function.
         */
        void writeTextShort(std::ostream& out) const {
            bool first = true;
            for (const auto& [index, value] : grid_) {
                if (! first)
                    out << ", ";
                first = false;
                out << "[(";
                index.writeTextShort(out);
                out << "), " << value.str() << ']';
            }
        }
};

/**
 * A sparse grid whose entries live in a ring.  Here entries are only
 * stored if they are non-zero; any entry that is not stored is
 * treated as zero.
 *
 * \tparam T the type of each entry.  This must be comparable against
 * the integer 0, and must support the += operator.
 *
 * \ingroup maths
 */
template <typename T>
class SparseGridRing : public SparseGrid<T> {
    public:
        using typename SparseGrid<T>::Index;

        /**
         * Creates a zero grid whose indices are k-tuples.
         *
         * \param dim the number of coordinates k in each index.
         */
        explicit SparseGridRing(size_t dim) : SparseGrid<T>(dim) {}

        /**
         * Sets the entry at the given index.  If \a value is zero then
         * any existing entry at this index will be removed.
         */
        void setEntry(const Index& index, const T& value) {
            if (value == 0)
                this->grid_.erase(index);
            else
                this->grid_.insert_or_assign(index, value);
        }
        /**
         * Adds the given value to the entry at the given index.
         * If the result is zero then the entry will be removed.
         */
        void incEntry(const Index& index, const T& value) {
            if (value == 0)
                return;
            auto [pos, inserted] = this->grid_.try_emplace(index, value);
            if (! inserted) {
                pos->second += value;
                if (pos->second == 0)
                    this->grid_.erase(pos);
            }
        }
};

} // namespace regina

#endif

