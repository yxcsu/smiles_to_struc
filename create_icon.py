from PIL import Image, ImageDraw
import math

def create_icon():
    size = 512
    # Deep blue background
    bg_color = (26, 26, 46)  # #1a1a2e matching app BG
    # Cyan accent
    fg_color = (0, 212, 255) # #00d4ff matching app accent

    img = Image.new('RGB', (size, size), bg_color)
    draw = ImageDraw.Draw(img)

    cx, cy = size // 2, size // 2
    radius = 160

    # Calculate hexagon vertices
    points = []
    for i in range(6):
        angle_deg = 60 * i - 30
        angle_rad = math.radians(angle_deg)
        x = cx + radius * math.cos(angle_rad)
        y = cy + radius * math.sin(angle_rad)
        points.append((x, y))

    # Draw Hexagon
    # Draw thicker lines for outer ring
    draw.polygon(points, outline=fg_color, width=20)

    # Draw double bonds (inner lines)
    for i in [0, 2, 4]:
        p1 = points[i]
        p2 = points[(i+1)%6]
        
        # Scale down points towards center for inner bond
        scale = 0.75
        ip1x = cx + (p1[0] - cx) * scale
        ip1y = cy + (p1[1] - cy) * scale
        ip2x = cx + (p2[0] - cx) * scale
        ip2y = cy + (p2[1] - cy) * scale
        
        draw.line([(ip1x, ip1y), (ip2x, ip2y)], fill=fg_color, width=12)

    # Draw atoms (vertices)
    atom_radius = 24
    for x, y in points:
        draw.ellipse((x - atom_radius, y - atom_radius, x + atom_radius, y + atom_radius), fill=fg_color)
        # Inner white dot for detail
        r2 = 8
        draw.ellipse((x - r2, y - r2, x + r2, y + r2), fill="white")

    # Save
    img.save("icon.png")
    print("Icon generated: icon.png")

if __name__ == "__main__":
    create_icon()
