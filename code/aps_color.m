function rgb = aps_color(hex)
%APS_COLOR Original manuscript palette expressed as RGB triplets.
    hex = erase(hex, '#');
    rgb = sscanf(hex, '%2x%2x%2x', [1, 3]) / 255;
end
