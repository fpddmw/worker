#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Dimension {
    Mass,
    Volume,
    Energy,
    Area,
    Count,
    Transport,
}

#[derive(Clone, Copy, Debug)]
pub(super) struct AnnualVolume {
    canonical: f64,
    dimension: Dimension,
}

fn unit_basis(unit: &str) -> Option<(Dimension, f64)> {
    use Dimension::{Area, Count, Energy, Mass, Transport, Volume};
    if unit == "Mg" {
        return Some((Mass, 1_000.0));
    }
    if matches!(unit, "mJ" | "mWh") {
        // A lowercase SI prefix has a different magnitude.
        return None;
    }
    match unit.to_ascii_lowercase().as_str() {
        "g" => Some((Mass, 0.001)),
        "kg" | "千克" | "公斤" => Some((Mass, 1.0)),
        "t" | "tonne" | "tonnes" | "吨" => Some((Mass, 1_000.0)),
        "l" | "litre" | "liter" | "升" => Some((Volume, 0.001)),
        "m3" | "m^3" | "m³" | "立方米" => Some((Volume, 1.0)),
        "kj" => Some((Energy, 0.001)),
        "mj" => Some((Energy, 1.0)),
        "gj" => Some((Energy, 1_000.0)),
        "kwh" => Some((Energy, 3.6)),
        "mwh" => Some((Energy, 3_600.0)),
        "m2" | "m^2" | "m²" => Some((Area, 1.0)),
        "item" | "items" | "item(s)" | "unit" | "件" => Some((Count, 1.0)),
        "kg*km" | "kg·km" => Some((Transport, 1.0)),
        "t*km" | "t·km" => Some((Transport, 1_000.0)),
        _ => None,
    }
}

impl AnnualVolume {
    /// Only a complete amount, unit and annual period are eligible.
    pub(super) fn parse(text: &str) -> Option<Self> {
        let (number, basis) = text.trim().split_once(char::is_whitespace)?;
        let basis = basis.trim();
        let lowercase = basis.to_ascii_lowercase();
        let suffix = ["/year", "/yr", "/a", " per year", "/年"]
            .into_iter()
            .find(|suffix| lowercase.ends_with(suffix))?;
        let unit = basis[..basis.len() - suffix.len()].trim_end();
        let (dimension, scale) = unit_basis(unit)?;
        if number.contains(',') {
            let (integral, fractional) = number.split_once('.').unwrap_or((number, ""));
            let mut groups = integral.split(',');
            let leading = groups.next()?.trim_start_matches('+');
            if !(1..=3).contains(&leading.len())
                || !leading.bytes().all(|byte| byte.is_ascii_digit())
                || !groups.all(|group| {
                    group.len() == 3 && group.bytes().all(|byte| byte.is_ascii_digit())
                })
                || !fractional.bytes().all(|byte| byte.is_ascii_digit())
            {
                return None;
            }
        }
        let canonical = number.replace(',', "").parse::<f64>().ok()? * scale;
        (canonical.is_finite() && canonical > 0.0).then_some(Self {
            canonical,
            dimension,
        })
    }

    pub(super) fn in_reference_unit(self, reference: &str) -> Option<f64> {
        let (dimension, scale) = unit_basis(reference.trim())?;
        let quantity = self.canonical / scale;
        (self.dimension == dimension && quantity.is_finite() && quantity > 0.0).then_some(quantity)
    }

    pub(super) fn agrees_with(self, other: Self) -> bool {
        self.dimension == other.dimension
            && (self.canonical - other.canonical).abs() / self.canonical.max(other.canonical)
                <= 1e-12
    }
}

#[cfg(test)]
mod tests {
    use super::AnnualVolume;

    #[test]
    fn annual_volume_requires_exact_basis_and_normalizes_dimensions() {
        assert_eq!(
            AnnualVolume::parse("1 t/year")
                .unwrap()
                .in_reference_unit("kg"),
            Some(1_000.0)
        );
        assert_eq!(
            AnnualVolume::parse("500 kg/year")
                .unwrap()
                .in_reference_unit("t"),
            Some(0.5)
        );
        assert_eq!(
            AnnualVolume::parse("1,000.5 kg/year")
                .unwrap()
                .in_reference_unit("kg"),
            Some(1_000.5)
        );
        assert_eq!(
            AnnualVolume::parse("1 MWh per year")
                .unwrap()
                .in_reference_unit("MJ"),
            Some(3_600.0)
        );
        assert_eq!(
            AnnualVolume::parse("1 t/year")
                .unwrap()
                .in_reference_unit("m3"),
            None
        );
        assert!(
            AnnualVolume::parse("1 t/year")
                .unwrap()
                .agrees_with(AnnualVolume::parse("1000 kg/year").unwrap())
        );
        for text in [
            "year 2024, 5000t",
            "1000 kg/year; normalization-only",
            "1000 kg",
            "1000",
            "0 kg/year",
            "1,0 kg/year",
            "NaN t/year",
            "1 unknown/year",
            "1 t/year plus exclusions",
        ] {
            assert!(AnnualVolume::parse(text).is_none(), "{text}");
        }
    }
}
