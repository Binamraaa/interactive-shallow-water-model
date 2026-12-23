// Drawing the water, the flow and the marks on the canvas.
(function (root) {
    // Blue is low, white is level, red is high: readable with the common kinds of colour blindness.
    const COLORS = [[33, 102, 172], [146, 197, 222], [247, 247, 247], [244, 165, 130], [178, 24, 43]];
    const INK = '29, 42, 51';

    class WaterView {
        constructor(canvas) {
            this.canvas = canvas;
            this.small = document.createElement('canvas'); // one pixel per cell, stretched smoothly
            this.dots = [];
        }

        // Matches the canvas to its size on screen, so lines stay sharp. Returns its width in CSS pixels.
        fit() {
            const width = this.canvas.clientWidth;
            const pixels = Math.round(width * Math.min(2, window.devicePixelRatio || 1));
            if (pixels && this.canvas.width !== pixels) this.canvas.width = this.canvas.height = pixels;
            return width;
        }

        // heights: flat n x n grid. flow(row, col) gives [east, south] in m/s.
        draw({ n, heights, scale, flow, flowStyle, fullArrow, marker, ring }) {
            const width = this.fit();
            if (!width) return;
            const g = this.canvas.getContext('2d');
            const ratio = this.canvas.width / width;
            g.setTransform(ratio, 0, 0, ratio, 0, 0);
            this.drawWater(g, n, heights, scale, width);
            const cell = width / n;
            if (flowStyle === 'arrows') this.drawArrows(g, n, flow, fullArrow, cell);
            if (flowStyle === 'dots') this.drawDots(g, cell);
            g.lineWidth = 1.2;
            if (ring) {
                g.strokeStyle = `rgba(${INK}, 0.9)`;
                g.setLineDash([4, 4]);
                g.beginPath();
                g.arc((ring[1] + 0.5) * cell, (ring[0] + 0.5) * cell, width / 8, 0, 2 * Math.PI);
                g.stroke();
            }
            const x = (marker[1] + 0.5) * cell, y = (marker[0] + 0.5) * cell;
            g.strokeStyle = `rgba(${INK}, 0.7)`;
            g.setLineDash([6, 5]);
            g.beginPath();
            g.moveTo(0, y);
            g.lineTo(width, y);
            g.stroke();
            g.setLineDash([]);
            g.fillStyle = '#fff';
            g.strokeStyle = `rgb(${INK})`;
            g.lineWidth = 1.5;
            g.beginPath();
            g.arc(x, y, 5, 0, 2 * Math.PI);
            g.fill();
            g.stroke();
        }

        drawWater(g, n, heights, scale, width) {
            const { small } = this;
            if (small.width !== n) {
                small.width = small.height = n;
                this.image = small.getContext('2d').createImageData(n, n);
            }
            const pixels = this.image.data;
            for (let i = 0; i < n * n; i++) {
                const t = Math.max(0, Math.min(3.9999, (heights[i] / scale + 1) * 2));
                const k = Math.floor(t);
                for (let j = 0; j < 3; j++) pixels[4 * i + j] = COLORS[k][j] + (COLORS[k + 1][j] - COLORS[k][j]) * (t - k);
                pixels[4 * i + 3] = 255;
            }
            small.getContext('2d').putImageData(this.image, 0, 0);
            g.imageSmoothingEnabled = true;
            g.imageSmoothingQuality = 'high';
            g.drawImage(small, 0, 0, width, width);
        }

        static arrowSpacing(n) { return Math.max(1, Math.round(n / 10)); }
        static arrowLength(n, width) { return 0.55 * WaterView.arrowSpacing(n) * width / n; }

        drawArrows(g, n, flow, fullArrow, cell) {
            const spacing = WaterView.arrowSpacing(n);
            const longest = WaterView.arrowLength(n, cell * n);
            g.strokeStyle = `rgba(${INK}, 0.6)`;
            g.lineWidth = 1;
            g.beginPath();
            for (let row = Math.floor(spacing / 2); row < n; row += spacing) {
                for (let col = Math.floor(spacing / 2); col < n; col += spacing) {
                    const [east, south] = flow(row, col);
                    const speed = Math.hypot(east, south);
                    if (!(speed > 0.06 * fullArrow)) continue;
                    const length = Math.min(speed / fullArrow, 1) * longest;
                    const dx = east / speed * length, dy = south / speed * length;
                    const x = (col + 0.5) * cell + dx / 2, y = (row + 0.5) * cell + dy / 2;
                    const barb = Math.min(5, 0.4 * length) / length;
                    g.moveTo(x - dx, y - dy);
                    g.lineTo(x, y);
                    for (const turn of [0.5, -0.5]) {
                        g.moveTo(x, y);
                        g.lineTo(x - barb * (dx * Math.cos(turn) - dy * Math.sin(turn)), y - barb * (dx * Math.sin(turn) + dy * Math.cos(turn)));
                    }
                }
            }
            g.stroke();
        }

        // The dots ride the flow, sped up a great deal so that the eye can follow it.
        moveDots(seconds, n, flow, fullArrow) {
            if (this.dotGrid !== n) { this.dots = []; this.dotGrid = n; }
            while (this.dots.length < 260) this.dots.push({ x: Math.random() * n, y: Math.random() * n, age: Math.random() * 4 });
            for (const dot of this.dots) {
                dot.age += seconds;
                const inside = dot.x >= 0 && dot.y >= 0 && dot.x < n && dot.y < n;
                if (dot.age > 4 || !inside) {
                    dot.x = Math.random() * n; dot.y = Math.random() * n; dot.age = 0;
                    continue;
                }
                const [east, south] = flow(Math.floor(dot.y), Math.floor(dot.x));
                const speed = Math.hypot(east, south);
                if (!(speed > 0)) continue;
                const move = Math.min(speed / fullArrow, 2) * n / 12 * seconds / speed;
                dot.x += east * move;
                dot.y += south * move;
            }
        }

        drawDots(g, cell) {
            for (const { x, y, age } of this.dots) {
                g.fillStyle = `rgba(${INK}, ${(0.75 * Math.min(1, age * 2, (4 - age) * 2)).toFixed(2)})`;
                g.beginPath();
                g.arc(x * cell, y * cell, 1.6, 0, 2 * Math.PI);
                g.fill();
            }
        }
    }

    root.WaterView = WaterView;
})(window);
