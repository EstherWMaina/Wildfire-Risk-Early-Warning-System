// ============================================
// INTEGRATED FOREST MONITORING (OPTIMIZED FOR MEMORY)
// Fixes: Increased tileScale, reduced chart resolution, added maxPixels
// ============================================

// ---------- 1. UNIFIED STUDY AREA ----------
// NOTE: These coordinates cover a HUGE area. 
// For charts to work, we must use a larger scale (e.g., 500m).
//var region = ee.Geometry.Rectangle([-70, -10, -50, 5]); 

Map.centerObject(region, 15);

// ---------- 2. INDEX FUNCTIONS ----------

function addLandsatIndices(image) {
  var ndvi = image.normalizedDifference(['SR_B5', 'SR_B4']).rename('NDVI');
  var ndwi = image.normalizedDifference(['SR_B5', 'SR_B6']).rename('NDWI');
  var nbr  = image.normalizedDifference(['SR_B5', 'SR_B7']).rename('NBR'); 
  var evi  = image.expression(
    '2.5 * ((NIR - RED) / (NIR + 6 * RED - 7.5 * BLUE + 1))', {
      'NIR': image.select('SR_B5'),
      'RED': image.select('SR_B4'),
      'BLUE': image.select('SR_B2')
    }).rename('EVI');
  return image.addBands([ndvi, ndwi, nbr, evi])
  .clip(region);
}

function addSentinelIndices(img) {
  var ndvi = img.normalizedDifference(['B8', 'B4']).rename('NDVI');
  var ndwi = img.normalizedDifference(['B8', 'B11']).rename('NDWI');
  var nbr  = img.normalizedDifference(['B8', 'B12']).rename('NBR');
  var evi  = img.expression(
    '2.5 * ((NIR - RED) / (NIR + 6 * RED - 7.5 * BLUE + 1))', {
      'NIR': img.select('B8'),
      'RED': img.select('B4'),
      'BLUE': img.select('B2')
    }).rename('EVI');
  return img.addBands([ndvi, ndwi, nbr, evi])
  .clip(region);
}

// ---------- 3. LANDSAT WORKFLOW (Optimized) ----------

var landsatCol = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
  .filterBounds(region)
  .filterDate('2015-01-01', '2023-12-31')
  .filter(ee.Filter.lt('CLOUD_COVER', 30))
  .map(addLandsatIndices);

var years = ee.List.sequence(2015, 2023);
var landsatAnnual = ee.ImageCollection.fromImages(
  years.map(function(year) {
    return landsatCol
      .filterDate(ee.Date.fromYMD(year, 1, 1), ee.Date.fromYMD(year, 12, 31))
      .select(['NDVI', 'NDWI', 'NBR', 'EVI'])
      .median()
      .set('year', year);
  })
);

// OPTIMIZATION: Calculate stats at 500m scale for charts to save memory
var landsatFC = ee.FeatureCollection(landsatAnnual.map(function(image) {
  var stats = image.reduceRegion({
    reducer: ee.Reducer.mean(),
    geometry: region,
    scale: 500,        // CHANGED: 30 -> 500 for memory safety
    maxPixels: 1e13,
    bestEffort: true,  // CHANGED: Auto-adjust scale if needed
    tileScale: 4       // CHANGED: Splits computation to avoid overflow
  });
  return ee.Feature(null, stats).set('year', image.get('year'));
}));

// Change Detection
var l8_early = landsatAnnual.filter(ee.Filter.eq('year', 2015)).first();
var l8_late  = landsatAnnual.filter(ee.Filter.eq('year', 2023)).first();

var l8_ndviChange = l8_late.select('NDVI').subtract(l8_early.select('NDVI')).rename('NDVI_Change');
var l8_nbrChange = l8_late.select('NBR').subtract(l8_early.select('NBR')).rename('NBR_Change');

// ---------- 4. SENTINEL-2 WORKFLOW (Optimized) ----------

var sentinelCol = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterBounds(region)
  .filterDate('2015-06-01', '2024-12-31')
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 30))
  .map(addSentinelIndices);

var periodRanges = [
  {start: '2015-06-01', end: '2019-12-31', label: '2015-2019', midYear: 2017},
  {start: '2020-01-01', end: '2024-12-31', label: '2020-2024', midYear: 2022}
];

var sentinelPeriods = ee.ImageCollection(
  periodRanges.map(function(range) {
    return sentinelCol
      .filterDate(range.start, range.end)
      .select(['NDVI', 'NDWI', 'NBR', 'EVI'])
      .median()
      .set('period_label', range.label)
      .set('mid_year', range.midYear);
  })
);

// OPTIMIZATION: Calculate stats at 500m scale for charts
var sentinelFC = ee.FeatureCollection(sentinelPeriods.map(function(img) {
  var stats = img.reduceRegion({
    reducer: ee.Reducer.mean(),
    geometry: region,
    scale: 500,       // CHANGED: 20 -> 500 for memory safety
    maxPixels: 1e13,
    bestEffort: true,
    tileScale: 4
  });
  return ee.Feature(null, stats)
    .set('Period', img.get('period_label'))
    .set('Year', img.get('mid_year'));
}));

var s2_first = sentinelPeriods.filter(ee.Filter.eq('period_label', '2015-2019')).first();
var s2_last  = sentinelPeriods.filter(ee.Filter.eq('period_label', '2020-2024')).first();
var s2_ndviChange = s2_last.select('NDVI').subtract(s2_first.select('NDVI')).rename('S2_NDVI_Change');

// ---------- 5. REFERENCE DATA ----------
var hansen = ee.Image('UMD/hansen/global_forest_change_2022_v1_10').clip(region);
var forestLoss = hansen.select('loss');
var forestGain = hansen.select('gain'); 

// ---------- 6. VISUALIZATION ----------

var ndviVis = {min: -0.2, max: 0.8, palette: ['brown', 'yellow', 'green']};
var changeVis = {min: -0.3, max: 0.3, palette: ['red', 'white', 'green']};
var fireVis = {min: -0.4, max: 0.4, palette: ['red', 'white', 'green']};

// Add Layers
Map.addLayer(hansen.select('treecover2000'), {min: 0, max: 100, palette: ['black', 'green']}, 'Forest Cover 2000 (Hansen)', false);
Map.addLayer(forestLoss.updateMask(forestLoss), {palette: ['red']}, 'Forest Loss');
Map.addLayer(forestGain.updateMask(forestGain), {palette: ['blue']}, 'Forest Gain'); 

Map.addLayer(l8_ndviChange, changeVis, 'NDVI Change (Loss/Gain)', false);
Map.addLayer(l8_nbrChange, fireVis, 'Potential Fire Impact (L8 NBR)', true);

Map.addLayer(s2_first.select('NDVI'), ndviVis, 'NDVI (2015-2019)', false);
Map.addLayer(s2_last.select('NDVI'), ndviVis, 'NDVI (2020-2024)', true);
Map.addLayer(s2_ndviChange, changeVis, 'NDVI Change (High Res)', true);

// ---------- 7. CHARTS (Safe Mode) ----------

var chartL8 = ui.Chart.feature.byFeature({
  features: landsatFC,
  xProperty: 'year',
  yProperties: ['NDVI', 'NDWI', 'NBR', 'EVI']
}).setChartType('LineChart')
  .setOptions({
    title: 'Long-Term Trends (L8 Resampled to 500m)',
    hAxis: {title: 'Year', format: '####'},
    vAxis: {title: 'Index Value'},
    lineWidth: 2,
    pointSize: 4
  });

var chartS2 = ui.Chart.feature.byFeature({
  features: sentinelFC,
  xProperty: 'Period',
  yProperties: ['NDVI', 'NDWI', 'NBR', 'EVI']
}).setChartType('ColumnChart')
  .setOptions({
    title: 'Period Comparison (S2 Resampled to 500m)',
    hAxis: {title: 'Period'},
    vAxis: {title: 'Median Index Value'},
  });

print(chartL8);
print(chartS2);

// ---------- 8. EXPORTS (High Res Preserved) ----------

// We keep high resolution (30m/20m) for exports, but increase maxPixels
Export.image.toDrive({
  image: l8_ndviChange,
  description: 'Landsat_NDVI_Change',
  scale: 30,
  region: region,
  maxPixels: 1e13, // CHANGED: Allowed larger exports
  fileFormat: 'GeoTIFF'
});

Export.image.toDrive({
  image: l8_nbrChange, 
  description: 'Landsat_Fire_Impact_NBR',
  scale: 30,
  region: region,
  maxPixels: 1e13,
  fileFormat: 'GeoTIFF'
});

Export.table.toDrive({
  collection: landsatFC,
  description: 'Stats_Landsat_Annual',
  fileFormat: 'CSV'
});

print('Optimization applied: Charts are now approximate (500m scale) to fix memory error.');

// ---------- 4. MAP LAYERS ----------
// Define vis params
var ndviVis = {min: -0.2, max: 0.8, palette: ['brown', 'yellow', 'green']};
var changeVis = {min: -0.3, max: 0.3, palette: ['red', 'white', 'green']};
var fireVis = {min: -0.4, max: 0.4, palette: ['red', 'white', 'green']};

// Add all layers (set visibility to false by default except for Fire Impact)
var layer1 = Map.addLayer(hansen.select('treecover2000'), {min: 0, max: 100, palette: ['black', 'green']}, 'Hansen Tree Cover 2000', false);
var layer2 = Map.addLayer(forestLoss.updateMask(forestLoss), {palette: ['red']}, 'Forest Loss', false);
var layer3 = Map.addLayer(forestGain.updateMask(forestGain), {palette: ['blue']}, 'Forest Gain', false);
var layer4 = Map.addLayer(l8_ndviChange, changeVis, 'NDVI Change (Loss/Gain)', false);
var layer5 = Map.addLayer(l8_nbrChange, fireVis, 'Potential Fire Impact (NBR)', true);
var layer6 = Map.addLayer(s2_last.select('NDVI'), ndviVis, 'Latest S2 NDVI (High Res)', false);
var layer7 = Map.addLayer(s2_first.select('NDVI'), ndviVis, 'NDVI (2015-2019)', false);
var layer8 = Map.addLayer(s2_last.select('NDVI'), ndviVis, 'NDVI (2020-2024)', true);
var layer9 = Map.addLayer(s2_ndviChange, changeVis, 'NDVI Change (High Res)', true);

// ---------- 5. UI: LAYER TOGGLE PANEL ----------
var panel = ui.Panel({
  style: {width: '250px', position: 'bottom-left', padding: '8px 15px'}
});

var title = ui.Label({
  value: 'Forest Monitoring Layers',
  style: {fontSize: '18px', fontWeight: 'bold', margin: '0 0 10px 0'}
});
panel.add(title);

var addCheckbox = function(label, layer, defaultValue) {
  var checkbox = ui.Checkbox({
    label: label,
    value: defaultValue,
    onChange: function(checked) {
      layer.setShown(checked);
    }
  });
  panel.add(checkbox);
};

addCheckbox('Tree Cover 2000', layer1, false);
addCheckbox('Forest Loss (Red)', layer2, false);
addCheckbox('Forest Gain (Blue)', layer3, false);
addCheckbox('NDVI Vegetation Change', layer4, false);
addCheckbox('Fire Impact (NBR Change)', layer5, true);
addCheckbox('2024 NDVI', layer6, false);
addCheckbox('NDVI (2015-2019)', layer7, false);
addCheckbox('NDVI (2020-2024', layer8, true);
addCheckbox('NDVI Change (High Res)', layer9, true);


Map.add(panel);

// ---------- 6. UI: LEGEND KEY ----------
var legend = ui.Panel({
  style: {position: 'bottom-right', padding: '8px 15px'}
});

var legendTitle = ui.Label({
  value: 'Map Legend',
  style: {fontWeight: 'bold', fontSize: '14px', margin: '0 0 4px 0'}
});
legend.add(legendTitle);

var makeRow = function(color, name) {
  var colorBox = ui.Label({
    style: {backgroundColor: color, padding: '8px', margin: '0 0 4px 0'}
  });
  var description = ui.Label({
    value: name,
    style: {margin: '0 0 4px 6px'}
  });
  return ui.Panel({
    widgets: [colorBox, description],
    layout: ui.Panel.Layout.Flow('horizontal')
  });
};

legend.add(makeRow('red', 'Loss / Burn / Damage'));
legend.add(makeRow('white', 'No Significant Change'));
legend.add(makeRow('green', 'Gain / Healthy Forest'));
legend.add(makeRow('blue', 'Hansen Forest Gain'));
legend.add(makeRow('black', 'Non-Forest (Year 2000)'));

print('Dashboard Loaded. Use the left panel to toggle layers.');

Map.add(legend);

// Creates the main UI panel with a title, subtitle, input box, button, and contact info.

// Create a title
/*var title = ui.Label({
  value: 'Mary Okelo Conservancy Monitoring Dashboard',
  style: {fontSize: '24px', fontWeight: 'bold', textAlign: 'center'}
});

var descriptionLabel = ui.Label({
  value: "This analysis provides a multi-sensor framework for monitoring long-term "+
         "forest dynamics and recent ecological shifts by integrating the historical  " +
         "continuity of Landsat 8/9 (2015–2023) with the high-resolution capabilities " +
         "of Sentinel-2. By calculating a suite of spectral indices, including NDVI " +
         "(Vegetation Health), NBR (Burn Severity), NDWI (Moisture Stress), and EVI (Biomass), " +
         "the system identifies patterns of forest degradation, recovery, and fire vulnerability. ",
  style: {
    fontSize: '15px',
    color: '#333333',
    margin: '0 0 10px 0',
    whiteSpace: 'normal',  // Allow text wrapping
    maxWidth: '520px',  // Optional: adjust width as needed
    position: 'top-left'
  }
});

// Add title to the map
Map.add(ui.Panel({widgets: [title], style: {position: 'top-left'}}));
*/
//Edits
var titleLabel = ui.Label({
  value: "Mary Okelo Conservancy Monitoring Dashboard",
  style: {
    fontWeight: 'bold',
    fontSize: '22px',
    color: '#1d3c34',
    margin: '0 0 5px 0',
     position: 'top-left'
  }
});

var descriptionLabel = ui.Label({
  value: "This analysis provides a multi-sensor framework for monitoring long-term "+
         "forest dynamics and recent ecological shifts by integrating the historical  " +
         "continuity of Landsat 8/9 (2015–2023) with the high-resolution capabilities " +
         "of Sentinel-2. By calculating a suite of spectral indices, including NDVI " +
         "(Vegetation Health), NBR (Burn Severity), NDWI (Moisture Stress), and EVI (Biomass), " +
         "the system identifies patterns of forest degradation, recovery, and fire vulnerability. ",
  style: {
    fontSize: '15px',
    color: '#333333',
    margin: '0 0 10px 0',
    whiteSpace: 'normal',  // Allow text wrapping
    maxWidth: '520px',  // Optional: adjust width as needed
    position: 'top-left'
  }
});

// Add title to the map
//Map.add(ui.Panel({widgets: [title], style: {position: 'top-left'}}));
Map.add(titleLabel);
Map.add(descriptionLabel);
// ---------- 6. UI: ANALYTICS PANEL (RIGHT) ----------
var chartPanel = ui.Panel({
  style: {width: '350px', position: 'top-right', padding: '8px', shown: true}
});

var chartTitle = ui.Label('Forest Analytics Time-Series', {fontWeight: 'bold', fontSize: '16px'});
var closeButton = ui.Button({label: 'Close Charts', onClick: function() { chartPanel.style().set('shown', false) }});
chartPanel.add(ui.Panel([chartTitle, closeButton], ui.Panel.Layout.Flow('horizontal')));

// Chart 1: Landsat NDVI Time Series
var ndviChart = ui.Chart.feature.byFeature(landsatFC, 'year', ['NDVI'])
  .setOptions({title: 'Annual Mean NDVI', vAxis: {title: 'NDVI'}, hAxis: {format: '####'}, colors: ['green']});

// Chart 2: Multi-Index (Fire & Water)
var multiChart = ui.Chart.feature.byFeature(landsatFC, 'year', ['NBR', 'NDWI'])
  .setOptions({title: 'Fire (NBR) & Water (NDWI) Trends', vAxis: {title: 'Value'}, hAxis: {format: '####'}, colors: ['orange', 'blue']});

chartPanel.add(ndviChart);
chartPanel.add(multiChart);
Map.add(chartPanel);

// Button to bring charts back if closed
var openButton = ui.Button({label: '📊 Show Charts', style: {position: 'top-right'}, 
  onClick: function() { chartPanel.style().set('shown', true) }});
Map.add(openButton);