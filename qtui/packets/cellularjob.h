
/**************************************************************************
 *                                                                        *
 *  Regina - A Normal Surface Theory Calculator                           *
 *  Qt User Interface                                                     *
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

/*! \file cellularjob.h
 *  \brief Hands results from a background CellularData computation to
 *  the Cellular Info tabs.
 */

#ifndef __CELLULARJOB_H
#define __CELLULARJOB_H

#include <atomic>
#include <memory>
#include <mutex>
#include <utility>
#include <vector>
#include <QString>

/**
 * The shared state of one background computation for a Cellular Info tab.
 *
 * The worker thread owns its own copy of the triangulation and its own
 * CellularData, and never touches the user interface: it only posts
 * finished rows here.  The tab polls this object from the GUI thread
 * (with a timer) and fills in each row as it arrives.
 *
 * Both sides hold a shared pointer, so the job outlives whichever side
 * finishes first.  To abandon a job (the tab closes, the packet changes,
 * or the user presses Cancel), set \a cancel: the worker stops before
 * its next row.  A row already in progress runs to completion in the
 * background, but its result is never shown.
 */
struct CellularJob {
    /** Set by the GUI to ask the worker to stop between rows. */
    std::atomic<bool> cancel { false };

    /** Guards everything below. */
    std::mutex mutex;
    /** Rows finished but not yet shown: (row id, rich text). */
    std::vector<std::pair<int, QString>> results;
    /** The number of rows finished so far. */
    int done = 0;
    /** The total number of rows that this job computes. */
    int total = 0;
    /** True once the worker has stopped, finished or not. */
    bool finished = false;
    /** The TeX of the cohomology ring, once known. */
    QString ringTeX;

    /**
     * Called by the worker: hand over one finished row.
     */
    void post(int row, const QString& text) {
        std::scoped_lock lock(mutex);
        results.emplace_back(row, text);
        ++done;
    }

    /**
     * Called by the worker as its last action.
     */
    void finish() {
        std::scoped_lock lock(mutex);
        finished = true;
    }

    /**
     * Called by the GUI: take the rows finished since the last call.
     */
    std::vector<std::pair<int, QString>> take() {
        std::scoped_lock lock(mutex);
        std::vector<std::pair<int, QString>> ans;
        ans.swap(results);
        return ans;
    }
};

#endif
