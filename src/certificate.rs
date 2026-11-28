use anyhow::Result;
use rug::Integer;
use serde::{Deserialize, Deserializer, Serialize, Serializer};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Certificate {
    pub n_inequalities: usize,
    pub dimension: usize,
    pub inequalities: Vec<Inequality>,
    pub items: Vec<VertexItem>,
    pub graph: SimplexGraph,
    pub neighbors: Vec<Vec<usize>>,
    pub geom_edge_lifts: Vec<Vec<(usize, usize)>>,
    pub root: Root,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Inequality {
    /// Integer coefficients after clearing denominators in this row.
    #[serde(with = "decimal_vec")]
    pub a: Vec<Integer>,

    /// Integer right-hand side after clearing denominators in this row.
    #[serde(with = "decimal")]
    pub b: Integer,
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq, PartialOrd, Ord)]
pub struct VertexCoords {
    /// Integer numerators over the common denominator.
    #[serde(with = "decimal_vec")]
    pub num: Vec<Integer>,

    /// Common positive denominator, encoded as BigN in the binary format.
    #[serde(with = "decimal")]
    pub den: Integer,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct VertexItem {
    pub incident: Vec<usize>,
    pub vertex: VertexCoords,

    /// A complete face flag above this point.
    ///
    /// `flag.0[k]` is a local index into `incident`. The corresponding
    /// inequality cuts the face at level `k`. `flag.1[k]` is the global item
    /// index of a feasible point witnessing that this cut is strict.
    pub flag: (Vec<usize>, Vec<usize>),
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GraphLabel {
    pub simplex: Vec<usize>,
    pub owner: usize,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SimplexGraph {
    pub g: Vec<Vec<usize>>,
    pub lbl: Vec<GraphLabel>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Root {
    /// Index of the distinguished facet in the facet table.
    pub root_index: usize,
    /// Position of i*_j in the sorted simplex label, for each j.
    pub perm: Vec<usize>,
    /// The d integer hyperplane normals f_j, one vector per entry.
    #[serde(with = "decimal_matrix")]
    pub sep_vectors: Vec<Vec<Integer>>,
    /// For each f_j, sorted global indices of inequalities active at the root
    /// whose normals have nonpositive scalar product with f_j.
    pub sep_normal_sets: Vec<Vec<usize>>,
    /// One zero-based j per other simplex of this owner, in graph-label order.
    pub sep_indices: Vec<usize>,
}

fn parse_decimal<E: serde::de::Error>(value: &str) -> std::result::Result<Integer, E> {
    Integer::parse(value.trim())
        .map(Integer::from)
        .map_err(|_| E::custom("invalid decimal integer"))
}

mod decimal {
    use super::*;

    pub fn serialize<S>(value: &Integer, serializer: S) -> std::result::Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        serializer.serialize_str(&value.to_string())
    }

    pub fn deserialize<'de, D>(deserializer: D) -> std::result::Result<Integer, D::Error>
    where
        D: Deserializer<'de>,
    {
        parse_decimal(&String::deserialize(deserializer)?)
    }
}

mod decimal_vec {
    use super::*;

    pub fn serialize<S>(values: &[Integer], serializer: S) -> std::result::Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        values
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .serialize(serializer)
    }

    pub fn deserialize<'de, D>(deserializer: D) -> std::result::Result<Vec<Integer>, D::Error>
    where
        D: Deserializer<'de>,
    {
        Vec::<String>::deserialize(deserializer)?
            .into_iter()
            .map(|value| parse_decimal(&value))
            .collect()
    }
}

mod decimal_matrix {
    use super::*;

    pub fn serialize<S>(
        values: &[Vec<Integer>],
        serializer: S,
    ) -> std::result::Result<S::Ok, S::Error>
    where
        S: Serializer,
    {
        values
            .iter()
            .map(|row| row.iter().map(ToString::to_string).collect::<Vec<_>>())
            .collect::<Vec<_>>()
            .serialize(serializer)
    }

    pub fn deserialize<'de, D>(
        deserializer: D,
    ) -> std::result::Result<Vec<Vec<Integer>>, D::Error>
    where
        D: Deserializer<'de>,
    {
        Vec::<Vec<String>>::deserialize(deserializer)?
            .into_iter()
            .map(|row| {
                row.into_iter()
                    .map(|value| parse_decimal(&value))
                    .collect::<std::result::Result<Vec<_>, D::Error>>()
            })
            .collect()
    }
}

pub fn certificate_to_string(cert: &Certificate, pretty: bool) -> Result<String> {
    if pretty {
        Ok(serde_json::to_string_pretty(cert)?)
    } else {
        Ok(serde_json::to_string(cert)?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn integer_fields_round_trip_as_decimal_strings() {
        let coords = VertexCoords {
            num: vec![Integer::from(-7), Integer::from(1) << 200usize],
            den: Integer::from(11),
        };
        let json = serde_json::to_string(&coords).unwrap();
        assert!(json.contains("\"-7\""));
        let large = Integer::from(1) << 200usize;
        assert!(json.contains(&format!("\"{large}\"")));
        assert_eq!(serde_json::from_str::<VertexCoords>(&json).unwrap(), coords);
    }

    #[test]
    fn vertex_item_flag_round_trips_as_two_index_sequences() {
        let item = VertexItem {
            incident: vec![0, 2, 5],
            vertex: VertexCoords {
                num: vec![Integer::from(1), Integer::from(-2)],
                den: Integer::from(3),
            },
            flag: (vec![2, 0], vec![4, 1]),
        };

        let json = serde_json::to_string(&item).unwrap();
        assert_eq!(
            json,
            r#"{"incident":[0,2,5],"vertex":{"num":["1","-2"],"den":"3"},"flag":[[2,0],[4,1]]}"#
        );

        let decoded: VertexItem = serde_json::from_str(&json).unwrap();
        assert_eq!(decoded.incident, item.incident);
        assert_eq!(decoded.vertex, item.vertex);
        assert_eq!(decoded.flag, item.flag);
    }
}
