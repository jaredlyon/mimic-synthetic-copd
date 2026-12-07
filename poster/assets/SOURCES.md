# Official UC Irvine poster logos

Retrieved: 2026-11-18. Downloaded with `curl -fL`; artwork is unmodified.

## Left: UC Irvine primary identifier

- File: `logo_left.svg` (white/reversed, transparent background).
- Exact asset: https://web.communications.uci.edu/assets/peltason/ucirvine-wordmark.svg
- Official page using this asset in its header and footer: https://brand.uci.edu/logos/index.php
- Vector viewBox: `0 0 266 45`; white paths, not a 266-pixel raster. Convert proportionally to a transparent PNG at least 1200 pixels wide as `logo_left.png` before building. Do not place white artwork on a white tile.
- Raster candidate: https://brand.uci.edu/logos/_img/ucirvine-white.png
- The official color-preview script names that candidate: https://brand.uci.edu/logos/_assets/logo-variations-min.js
- The candidate downloaded as a genuine PNG but its IHDR is only 266 × 45, below the print-resolution requirement; it was removed rather than enlarged. No suitable publicly downloadable high-resolution primary PNG was located. The official full logo library requires UCInetID: https://uci.widencollective.com/category/216

## Right: Donald Bren School of Information & Computer Sciences

- File: `logo_right.png` (white/reversed, transparent background).
- Exact asset: https://ics.uci.edu/wp-content/uploads/2025/03/Style6-UCI24_Bren_ICS_LF2L-SchoolofICS-white-1440x263.png
- Official page using this exact asset in its footer: https://ics.uci.edu/
- PNG signature verified with `head -c 8` and `od`: `89 50 4e 47 0d 0a 1a 0a`. IHDR width/height decoded from bytes 16–23: **1440 × 263**.
- Statistics-specific lockup search: https://stat.ics.uci.edu/ uses the Bren ICS logo and a separate HTML “Department of Statistics” label, not a department-specific graphic. No public department-specific lockup was located; the school logo is used without inventing a lockup.
- Department-page graphic URLs inspected in the page markup (not downloaded): https://stat.ics.uci.edu/wp-content/uploads/sites/3/2025/07/Style2-UCI24_Bren_ICS_LF2L-SchoolofICS-blue-cropped-1024x131.png and https://stat.ics.uci.edu/wp-content/uploads/sites/3/2025/07/Style2-UCI24_Bren_ICS_LF2L-SchoolofICS-white-cropped-1024x199.png
- Place directly on the blue header, not on a white tile.

## Usage terms and guidance found

- https://brand.uci.edu/logos/index.php identifies the primary logo as the official mark for external communications and formal internal communications. Minimum height is 3/16 inch; it must remain recognizable and readable. Maintain a clear zone equal to the width of the primary identifier’s “U”; additional artwork or logos must not be locked up with it. Gold/white versions are intended for PMS 7685 or darker backgrounds with sufficient contrast.
- https://brand.uci.edu/logos/unacceptable-usage.php requires proportional scaling; no distortion, altered typeface, added design elements, changed element relationships/configuration, or illegible backgrounds. It explicitly forbids placing a light signature on white.
- The brand page carries “© 2026 UC Regents” and links to https://uci.edu/copyright/ and https://trademarks.uci.edu/ . No open-source or unrestricted redistribution license was stated on the inspected pages. These remain official university marks, not public-domain artwork; use is subject to university brand/trademark guidance.
