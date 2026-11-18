/* Bin line in region headers for MetaSMASH, from regions_data/bins.js */

function regionBinLine(anchor) {
    var info = typeof regionBins !== "undefined" ? regionBins[anchor] : null;
    if (!info) {
        return "";
    }
    var escape = function (s) {
        return String(s).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;")
            .replace(/"/g, "&quot;").replace(/'/g, "&#39;");
    };
    var html = 'Bin <a href="bins.html#bin=' + encodeURIComponent(info.bin) + '">' + escape(info.bin) + '</a>';
    if (info.quality) {
        html += " · " + info.quality + " (" + info.completeness.toFixed(1) + "% / "
            + info.contamination.toFixed(1) + "%)";
    }
    if (info.taxonomy) {
        html += " · " + escape(info.taxonomy);
    }
    return '<div class="region-bin-line">' + html + '</div>';
}
