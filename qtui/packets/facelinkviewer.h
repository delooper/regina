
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


/*! \file facelinkviewer.h
 *  \brief Zoomable SVG pictures, and a window showing a face link.
 */

#ifndef __FACELINKVIEWER_H
#define __FACELINKVIEWER_H

#include "../reginaqt.h"

#include <QByteArray>
#include <QDialog>
#include <QGraphicsView>
#include <QWidget>

class QGraphicsSvgItem;
class QSvgRenderer;

/**
 * A graphics view that zooms with the mouse wheel (about the cursor)
 * and pans by dragging.  The scene is redrawn from vector data at
 * every zoom level, so the picture stays sharp.
 */
class ZoomableSvgView : public QGraphicsView {
    Q_OBJECT

    public:
        ZoomableSvgView(QWidget* parent = nullptr);

        void zoomBy(double factor);
        void fit();

    protected:
        void wheelEvent(QWheelEvent* event) override;
        void resizeEvent(QResizeEvent* event) override;

    private:
        bool fitted_ { true };
};

/**
 * A zoomable SVG picture with a row of buttons beneath it:
 * zoom in, zoom out, fit, copy (as SVG and as an image) and save as SVG.
 */
class SvgPicture : public QWidget {
    Q_OBJECT

    private:
        QByteArray svg_;
        QString saveName_;
        ZoomableSvgView* view_;
        QSvgRenderer* renderer_;
        QGraphicsSvgItem* item_ { nullptr };

    public:
        SvgPicture(QWidget* parent = nullptr);

        /**
         * Show the given SVG document.  The given name (without
         * extension) is offered as the default file name when saving.
         */
        void setSvg(QByteArray svg, const QString& saveName);

    private:
        void save();
        void copy();
};

/**
 * A modeless window showing an SVG picture (typically the link of a
 * vertex or edge of a triangulation), with zoom, fit, copy and save.
 *
 * The picture is a snapshot: it does not change if the triangulation
 * is later edited.
 */
class FaceLinkViewer : public QDialog {
    Q_OBJECT

    public:
        FaceLinkViewer(QWidget* parent, QByteArray svg, QString title);
};

#endif
