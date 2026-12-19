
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


#include "facelinkviewer.h"
#include "../reginasupport.h"

#include <QApplication>
#include <QClipboard>
#include <QDialogButtonBox>
#include <QFile>
#include <QFileDialog>
#include <QGraphicsScene>
#include <QGraphicsSvgItem>
#include <QLabel>
#include <QLayout>
#include <QMimeData>
#include <QPushButton>
#include <QSvgRenderer>
#include <QWheelEvent>
#include <QImage>
#include <QPainter>
#include <algorithm>
#include <cmath>

ZoomableSvgView::ZoomableSvgView(QWidget* parent) : QGraphicsView(parent) {
    setDragMode(QGraphicsView::ScrollHandDrag);
    setTransformationAnchor(QGraphicsView::AnchorUnderMouse);
    setResizeAnchor(QGraphicsView::AnchorViewCenter);
    setRenderHints(QPainter::Antialiasing | QPainter::TextAntialiasing |
        QPainter::SmoothPixmapTransform);
    setBackgroundBrush(Qt::white);
    // Repaint from the vector data rather than scaling cached pixels.
    setViewportUpdateMode(QGraphicsView::FullViewportUpdate);
}

void ZoomableSvgView::zoomBy(double factor) {
    // Keep the zoom within sensible bounds.
    double s = transform().m11() * factor;
    if (s < 0.02 || s > 200)
        return;
    scale(factor, factor);
    fitted_ = false;
}

void ZoomableSvgView::fit() {
    if (scene())
        fitInView(scene()->itemsBoundingRect(), Qt::KeepAspectRatio);
    fitted_ = true;
}

void ZoomableSvgView::wheelEvent(QWheelEvent* event) {
    int delta = event->angleDelta().y();
    if (delta == 0) {
        QGraphicsView::wheelEvent(event);
        return;
    }
    zoomBy(std::pow(1.0015, delta));
    event->accept();
}

void ZoomableSvgView::resizeEvent(QResizeEvent* event) {
    QGraphicsView::resizeEvent(event);
    if (fitted_)
        fit();
}

SvgPicture::SvgPicture(QWidget* parent) : QWidget(parent) {
    auto* layout = new QVBoxLayout(this);
    layout->setContentsMargins(0, 0, 0, 0);

    renderer_ = new QSvgRenderer(this);
    auto* scene = new QGraphicsScene(this);

    view_ = new ZoomableSvgView();
    view_->setScene(scene);
    view_->setWhatsThis(tr("<qt>Scroll to zoom, and drag to move.<p>"
        "The picture is drawn from vector graphics, so it stays sharp "
        "at any zoom level.</qt>"));
    layout->addWidget(view_, 1);

    auto* buttons = new QHBoxLayout();
    auto* zoomIn = new QPushButton(tr("Zoom In"));
    auto* zoomOut = new QPushButton(tr("Zoom Out"));
    auto* fitBtn = new QPushButton(tr("Fit"));
    auto* copyBtn = new QPushButton(tr("Copy"));
    auto* saveBtn = new QPushButton(tr("Save SVG..."));
    copyBtn->setToolTip(tr("Copy the picture to the clipboard, "
        "as SVG and as an image"));
    buttons->addWidget(new QLabel(tr("Scroll to zoom, drag to move.")));
    buttons->addStretch(1);
    for (auto* b : { zoomIn, zoomOut, fitBtn, copyBtn, saveBtn })
        buttons->addWidget(b);
    layout->addLayout(buttons);

    connect(zoomIn, &QPushButton::clicked, [this] { view_->zoomBy(1.25); });
    connect(zoomOut, &QPushButton::clicked, [this] { view_->zoomBy(0.8); });
    connect(fitBtn, &QPushButton::clicked, view_, &ZoomableSvgView::fit);
    connect(copyBtn, &QPushButton::clicked, this, &SvgPicture::copy);
    connect(saveBtn, &QPushButton::clicked, this, &SvgPicture::save);
}

void SvgPicture::setSvg(QByteArray svg, const QString& saveName) {
    svg_ = std::move(svg);
    saveName_ = saveName;
    renderer_->load(svg_);

    QGraphicsScene* scene = view_->scene();
    if (item_) {
        scene->removeItem(item_);
        delete item_;
    }
    item_ = new QGraphicsSvgItem();
    item_->setSharedRenderer(renderer_);
    // Do not cache a bitmap: redraw from the vector data at each zoom.
    item_->setCacheMode(QGraphicsItem::NoCache);
    scene->addItem(item_);
    scene->setSceneRect(item_->boundingRect());
    view_->resetTransform();
    view_->fit();
}

FaceLinkViewer::FaceLinkViewer(QWidget* parent, QByteArray svg,
        QString title) : QDialog(parent) {
    setAttribute(Qt::WA_DeleteOnClose);
    setWindowTitle(title);

    auto* layout = new QVBoxLayout(this);
    auto* picture = new SvgPicture();
    layout->addWidget(picture, 1);

    auto* buttons = new QDialogButtonBox(QDialogButtonBox::Close);
    layout->addWidget(buttons);
    connect(buttons, &QDialogButtonBox::rejected, this, &QDialog::close);

    resize(700, 750);
    picture->setSvg(std::move(svg), title.toLower().replace(' ', '-'));
}

void SvgPicture::save() {
    QString file = QFileDialog::getSaveFileName(this, tr("Save SVG"),
        saveName_ + ".svg", tr("SVG images (*.svg)"));
    if (file.isEmpty())
        return;
    QFile f(file);
    if (! f.open(QIODevice::WriteOnly) || f.write(svg_) != svg_.size()) {
        ReginaSupport::warn(this, tr("I could not save the picture."),
            tr("An error occurred while writing to %1.").arg(file));
    }
}

void SvgPicture::copy() {
    auto* data = new QMimeData();
    data->setData("image/svg+xml", svg_);
    data->setText(QString::fromUtf8(svg_));

    // Also offer a bitmap, for applications that cannot paste SVG.
    QSize size = renderer_->defaultSize();
    if (size.isValid() && ! size.isEmpty()) {
        double s = 2.0 * std::max(1.0, 1200.0 / std::max(size.width(),
            size.height()));
        if (s * std::max(size.width(), size.height()) > 4000)
            s = 4000.0 / std::max(size.width(), size.height());
        QImage img(size * s, QImage::Format_ARGB32);
        img.fill(Qt::white);
        QPainter p(&img);
        p.setRenderHint(QPainter::Antialiasing);
        renderer_->render(&p);
        p.end();
        data->setImageData(img);
    }
    QApplication::clipboard()->setMimeData(data);
}
