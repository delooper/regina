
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

/*! \file tri4algebra.h
 *  \brief Provides an algebra viewer for 4-manifold triangulations.
 */

#ifndef __TRI4ALGEBRA_H
#define __TRI4ALGEBRA_H

#include "triangulation/forward.h"
#include "../packettabui.h"

#include <memory>
#include <QString>

struct CellularJob;
class GroupWidget;
class QLabel;
class QPushButton;
class QTimer;
class QWidget;

namespace regina {
    class Packet;
};

/**
 * A triangulation page for viewing algebraic properties.
 */
class Tri4AlgebraUI : public PacketTabbedViewerTab {
    public:
        /**
         * Constructor.
         */
        Tri4AlgebraUI(regina::PacketOf<regina::Triangulation<4>>* packet,
                PacketTabbedUI* useParentUI);
};

/**
 * A triangulation page for viewing homology and the fundamental group.
 */
class Tri4HomologyFundUI : public QObject, public PacketViewerTab {
    private:
        /**
         * Packet details
         */
        regina::PacketOf<regina::Triangulation<4>>* tri;

        /**
         * Internal components
         */
        QWidget* ui;
        QLabel* labelH1;
        QLabel* labelH2;
        QLabel* labelH3;
        QLabel* H1;
        QLabel* H2;
        QLabel* H3;
        QLabel* iform;
        QLabel* fgMsg;
        GroupWidget* fgGroup;

    public:
        /**
         * Constructor.
         */
        Tri4HomologyFundUI(regina::PacketOf<regina::Triangulation<4>>* packet,
                PacketTabbedViewerTab* useParentUI);

        /**
         * PacketViewerTab overrides.
         */
        regina::Packet* getPacket() override;
        QWidget* getInterface() override;
        void refresh() override;

        /**
         * Notify us that the presentation has been simplified.
         */
        void fundGroupSimplified();
        /**
         * Note that preferences have changed.
         */
        void updatePreferences();

    private:
        /**
         * Update the static labels according to current unicode preferences.
         */
        void refreshLabels();
};

/**
 * A page for viewing detailed cellular information about a 4-manifold,
 * in the spirit of the 3-manifold Cellular Info page.
 *
 * Rows that Regina's own triangulation code answers quickly are filled
 * in at once.  The rest are computed one at a time by a background
 * thread, which works on its own copy of the triangulation; each row is
 * filled in as soon as it is ready, with progress shown in the tab.
 */
class Tri4CellularInfoUI : public QObject, public PacketViewerTab {
    private:
        /**
         * Packet details
         */
        regina::PacketOf<regina::Triangulation<4>>* tri;

        /**
         * The background computation for the current triangulation.
         */
        std::shared_ptr<CellularJob> job;

        /**
         * Internal components
         */
        QWidget* ui;
        QLabel* Cells;
        QLabel* DualCells;
        QLabel* EulerChar;
        QLabel* Homology;
        QLabel* BdryHomology;
        QLabel* Spin;
        QLabel* Progress;
        QPushButton* btnCancel;
        QLabel* BdryMap1;
        QLabel* BdryMap2;
        QLabel* IntForm;
        QLabel* Linking;
        QLabel* BdryLinking;
        QLabel* CupLength;
        QLabel* CohomologyRing;
        QPushButton* btnRingTeX;
        QLabel* Comments;
        QTimer* poll;
        QString ringTeX;

    public:
        /**
         * Constructor and destructor.
         */
        Tri4CellularInfoUI(regina::PacketOf<regina::Triangulation<4>>* packet,
                PacketTabbedViewerTab* useParentUI);
        ~Tri4CellularInfoUI() override;

        /**
         * PacketViewerTab overrides.
         */
        regina::Packet* getPacket() override;
        QWidget* getInterface() override;
        void refresh() override;

    private:
        /**
         * The label for each row that the background job fills in.
         */
        QLabel* rowLabel(int row);

        /**
         * Start the background job, abandoning any job already running.
         */
        void startJob();

        /**
         * Abandon the running job, if any.
         */
        void stopJob();

        /**
         * Show the rows that the background job has finished.
         */
        void collect();

        /**
         * Cancel the running job, or restart a cancelled one.
         */
        void cancelOrRestart();

        /**
         * Copy the TeX form of the cohomology ring to the clipboard.
         */
        void copyRingTeX();
};

#endif
