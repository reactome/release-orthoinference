package org.reactome.orthoinference;

import java.sql.PreparedStatement;
import java.sql.SQLException;
import java.util.*;

import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;
import org.gk.model.GKInstance;
import static org.gk.model.ReactomeJavaConstants.*;
import static org.reactome.util.general.CollectionUtils.safeList;

import org.gk.persistence.MySQLAdaptor;
import org.gk.schema.GKSchemaAttribute;
import org.gk.schema.GKSchemaClass;
import org.gk.schema.SchemaClass;

// GenerateInstance is meant to act as a catch-all for functions that are instance-oriented, such as creating, mocking, or identical-checking.
public class InstanceUtilities {
	
	private static final Logger logger = LogManager.getLogger();
	private static MySQLAdaptor dba; 
	private static GKInstance speciesInst;
	private static GKInstance instanceEditInst;
	private static Map<String,GKInstance> mockedIdenticals = new HashMap<>();
	private static final long DISEASE_PATHWAY_DB_ID = 1643685L;
	
	// Creates new instance that will be inferred based on the incoming instances class		
	public static GKInstance createNewInferredGKInstance(GKInstance instanceToBeInferred) throws Exception
	{
		GKInstance inferredInst = null;
		String reactionClass = instanceToBeInferred.getSchemClass().getName();
		if (reactionClass.matches(ReferenceIsoform)) 
		{
			reactionClass = ReferenceGeneProduct;
		}
		SchemaClass instanceClass = dba.getSchema().getClassByName(reactionClass);
		inferredInst = new GKInstance(instanceClass);
		inferredInst.setDbAdaptor(dba);
		inferredInst.addAttributeValue(created, instanceEditInst);
		if (instanceToBeInferred.getSchemClass().isValidAttribute(compartment) && instanceToBeInferred.getAttributeValue(compartment) != null) 
		{
			for (Object compartmentInst : instanceToBeInferred.getAttributeValuesList(compartment)) 
			{
				GKInstance compartmentInstGk = (GKInstance) compartmentInst;
				if (compartmentInstGk.getSchemClass().isa(Compartment)) 
				{
					inferredInst.addAttributeValue(compartment, compartmentInstGk);
				} else {
					GKInstance newCompartmentInst = createCompartmentInstance(compartmentInstGk);
					inferredInst.addAttributeValue(compartment, newCompartmentInst);
				}
			}
		}
		if (instanceToBeInferred.getSchemClass().isValidAttribute(species) && instanceToBeInferred.getAttributeValue(species) != null)
		{
			inferredInst.addAttributeValue(species, speciesInst);
		}
		return inferredInst;
	}
	
	// Some 'Compartment' instances were actually 'GO_CellularComponent' instances. This meant that the instances that
	// were pulled from the original instance's Compartment attribute could not be added to the new instance, due to them being
	// a GO_CellularComponent. This function is the workaround, producing a Compartment instance that contains all the same attribute values.
	@SuppressWarnings("unchecked")
	public static GKInstance createCompartmentInstance(GKInstance compartmentInstGk) throws Exception
	{
		logger.warn(compartmentInstGk + " is a " + compartmentInstGk.getSchemClass() + " instead of a Compartment -- creating new Compartment instance");
		SchemaClass compartmentClass = dba.getSchema().getClassByName(Compartment);
		GKInstance newCompartmentInst = new GKInstance(compartmentClass);
		newCompartmentInst.setDbAdaptor(dba);
		Collection<GKSchemaAttribute> compartmentAttributes = compartmentClass.getAttributes();
		for (GKSchemaAttribute compartmentAttribute : compartmentAttributes) 
		{
			if (!compartmentAttribute.getName().matches("DB_ID") && compartmentInstGk.getAttributeValue(compartmentAttribute.getName()) != null) 
			{
				for (Object attribute : compartmentInstGk.getAttributeValuesList(compartmentAttribute.getName())) 
				{
					newCompartmentInst.addAttributeValue(compartmentAttribute.getName(), attribute);
				}
			}
		}
		newCompartmentInst = checkForIdenticalInstances(newCompartmentInst, null);
		return newCompartmentInst;
	}

	// Equivalent to create_ghost from Perl; Returns a mock homologue that is needed in cases where an inference is rejected, but the
	// component isn't essential for the inference to be completed.
	public static GKInstance createMockGKInstance(GKInstance instanceToBeMocked) throws Exception
	{
		SchemaClass genomeEncodedEntityClass = dba.getSchema().getClassByName(GenomeEncodedEntity);
		GKInstance mockedInst = new GKInstance(genomeEncodedEntityClass);
		mockedInst.setDbAdaptor(dba);
		mockedInst.addAttributeValue(created, instanceEditInst);
		String mockedInstName = (String) instanceToBeMocked.getAttributeValue(name);
		mockedInst.addAttributeValue(name, "Ghost homologue of " + mockedInstName);
		mockedInst.addAttributeValue(_displayName, "Ghost homologue of " + instanceToBeMocked.getAttributeValue(_displayName));
		mockedInst.addAttributeValue(inferredFrom, instanceToBeMocked);
		mockedInst.addAttributeValue(species, speciesInst);
		mockedInst.addAttributeValue(compartment, instanceToBeMocked.getAttributeValue(compartment));
		
		// Caching based on an instance's defining attributes. This reduces the number of 'checkForIdenticalInstance' calls, which is slow.
		String cacheKey = getCacheKey((GKSchemaClass) mockedInst.getSchemClass(), mockedInst);
		if (mockedIdenticals.get(cacheKey) != null)
		{
			mockedInst = mockedIdenticals.get(cacheKey);
		} else {
			mockedInst = checkForIdenticalInstances(mockedInst, instanceToBeMocked);
			mockedIdenticals.put(cacheKey, mockedInst);
		}
		appendMultiValueReference(instanceToBeMocked, mockedInst, inferredTo);
		
		return mockedInst;
	}
	
	// Checks that equivalent instances don't already exist in the DB, substituting if they do
	public static GKInstance checkForIdenticalInstances(GKInstance inferredInst, GKInstance originalInst) throws Exception
	{
		@SuppressWarnings("unchecked")
		Collection<GKInstance> identicalInstances = dba.fetchIdenticalInstances(inferredInst);
		if (identicalInstances != null) 
		{
			if (identicalInstances.size() == 1) 
			{
				return identicalInstances.iterator().next();
			} else {
				// TODO: In future, could iterate through array of returned values and pull the 'most identical'. For now, this mimics Perl.
				return identicalInstances.iterator().next();
			}
		} else {
			if (inferredInst.getSchemClass().isa(PhysicalEntity)) {
				GKInstance orthoStableIdentifierInst = EventsInferrer.getStableIdentifierGenerator().generateOrthologousStableId(inferredInst, originalInst);
				inferredInst.addAttributeValue(stableIdentifier, orthoStableIdentifierInst);
			}
			dba.storeInstance(inferredInst);
			return inferredInst;
		}
	}
	// Checks if the instanceToCheck already contains the instanceToUse in the multi-value attribute
	@SuppressWarnings("unchecked")
	public static GKInstance addAttributeValueIfNecessary(GKInstance instanceToBeCheckedForExistingAttribute, GKInstance instanceContainingAttributeToBeChecked, String attribute) throws Exception
	{
		// Original version of this function had two checks: For 'multivalue attribute' and for 'instance-type object'. 
		// Now we know the only attributes being passed through here are inferredTo, inferredFrom, orthologousEvent, and hasEvent, which are all multivalue attribute classes.
		// We also know that it will always be a GKInstance passed through here (see arguments), so we are able to forego both checks.
		Collection<GKInstance> attributeInstancesFromInferredInstance = instanceToBeCheckedForExistingAttribute.getAttributeValuesList(attribute);
		Set<Long> dbIdsFromAttributeInstances = new HashSet<>();
		for (GKInstance attributeInstance : attributeInstancesFromInferredInstance) 
		{
			// Same latent hazard as appendMultiValueReference: an unresolvable link row loads as a
			// null element. Skip it rather than dereferencing.
			if (attributeInstance != null) {
				dbIdsFromAttributeInstances.add(attributeInstance.getDBID());
			}
		}
		boolean attributeExists = false;
		for (Long attributeInstanceDbId : dbIdsFromAttributeInstances) 
		{
			if (attributeInstanceDbId == instanceContainingAttributeToBeChecked.getDBID()) {
				attributeExists = true;
			}
		}
		if (!attributeExists) 
		{
			instanceToBeCheckedForExistingAttribute.addAttributeValue(attribute, instanceContainingAttributeToBeChecked);
		}
		return instanceToBeCheckedForExistingAttribute;
	}
	
	// MySQLAdaptor.updateInstanceAttribute persists a multi-valued attribute by deleting every row for
	// (instance, attribute) and reinserting all of them, one statement per value. For attributes held on
	// source-species instances whose lists grow by one per species -- inferredTo, inferredFrom,
	// orthologousEvent, modified -- that is quadratic across a release. Measured at 89,490 INSERTs for
	// inferredTo alone in a single species run, against 5,040 DELETEs.
	//
	// This appends a single row instead. The duplicate check that addAttributeValueIfNecessary performs is
	// preserved, so the resulting state is identical; only the persistence strategy differs. Where the link
	// table cannot be determined it falls back to updateInstanceAttribute rather than guessing, so a failure
	// degrades to the old behaviour instead of corrupting data.
	public static void appendMultiValueReference(GKInstance owner, GKInstance value, String attribute) throws Exception
	{
		if (owner.getDBID() == null || value.getDBID() == null) {
			// An unsaved owner has no rows to append to; let the normal store path handle it.
			dba.updateInstanceAttribute(owner, attribute);
			return;
		}

		Collection<GKInstance> existing = owner.getAttributeValuesList(attribute);
		for (GKInstance existingValue : existing)
		{
			// A link row whose target instance cannot be resolved in the DB loads as a null element
			// (seen for a dangling inferredFrom reference in the test slice). It can never match the
			// value being appended, so skip it instead of dereferencing it.
			if (existingValue != null && existingValue.getDBID() != null && existingValue.getDBID().equals(value.getDBID()))
			{
				return;
			}
		}

		// Capture the rank BEFORE adding the value. GKInstance materializes a multi-valued attribute
		// as a rank-indexed list padded to max_rank+1 (a missing rank loads as a null element -- seen
		// for 9945643, whose only inferredFrom row is at rank 1). So existing.size() before the add is
		// exactly max_rank+1, the correct next rank. Reading it after the add would be one too high
		// whenever getAttributeValuesList returns a live view of the internal list.
		int nextRank = existing.size();
		// Keep the in-memory instance consistent with the database for the remainder of the run.
		owner.addAttributeValue(attribute, value);

		String linkTable = getLinkTableName(owner, attribute);
		if (linkTable == null)
		{
			logger.warn("Could not determine link table for '" + attribute + "' on "
					+ owner.getSchemClass().getName() + " -- falling back to updateInstanceAttribute");
			dba.updateInstanceAttribute(owner, attribute);
			return;
		}

		String sql = "INSERT INTO " + linkTable
				+ " SET DB_ID=?, " + attribute + "_rank=?, " + attribute + "=?, " + attribute + "_class=?";
		try (PreparedStatement stmt = dba.getConnection().prepareStatement(sql))
		{
			stmt.setLong(1, owner.getDBID());
			stmt.setInt(2, nextRank);
			stmt.setLong(3, value.getDBID());
			stmt.setString(4, value.getSchemClass().getName());
			stmt.executeUpdate();
		}
		catch (SQLException e)
		{
			throw new SQLException("Failed to append '" + attribute + "' to " + owner + " via " + linkTable, e);
		}
	}

	// The link table for a multi-valued attribute is named <OriginClass>_2_<attributeName>, where the origin
	// class is the one that DEFINES the attribute, which may be a superclass of the instance's own class --
	// for example 'modified' is defined on DatabaseObject, so every class reads it from DatabaseObject_2_modified.
	// MySQLAdaptor.fetchDBIDsByAttributeValueCount builds the same convention from SchemaAttribute.getOrigin().
	//
	// Returns null when the attribute cannot be found among the instance class's own attributes. Inherited
	// attributes may not appear there, in which case callers fall back to updateInstanceAttribute.
	private static String getLinkTableName(GKInstance owner, String attribute)
	{
		try
		{
			GKSchemaClass ownerClass = (GKSchemaClass) owner.getSchemClass();
			// GKSchemaClass.getAttributes() returns a raw Collection, so a for-each directly on it
			// infers Object and fails to compile. Same workaround as createCompartmentInstance above.
			Collection<GKSchemaAttribute> ownerAttributes = ownerClass.getAttributes();
			for (GKSchemaAttribute schemaAttribute : ownerAttributes)
			{
				if (schemaAttribute.getName().equals(attribute))
				{
					return schemaAttribute.getOrigin().getName() + "_2_" + attribute;
				}
			}
		}
		catch (Exception e)
		{
			logger.warn("Exception looking up link table for '" + attribute + "'", e);
		}
		return null;
	}

	// Caching. This function goes through each defining attribute of the incoming instance and produces a string of the attribute values (DB IDs if the attribute is an instance).
	// This allows for identical instances held in memory to be used before trying to use fetchIdenticalInstances, which is expensive. 
	@SuppressWarnings("unchecked")
	public static String getCacheKey(GKSchemaClass instanceClass, GKInstance inferredInst) throws Exception
	{
		String key = "";
		for (GKSchemaAttribute definingAttr : (Collection<GKSchemaAttribute>) instanceClass.getDefiningAttributes())
		{
			if (definingAttr.isMultiple()) 
			{
				Collection<Object> multiValueAttributes = inferredInst.getAttributeValuesList(definingAttr.getName());
				if (multiValueAttributes.size() > 0)
				{
					for (Object attribute : multiValueAttributes)
					{
						if (attribute.getClass().getSimpleName().equals("GKInstance"))
						{
							GKInstance gkInstance = (GKInstance) attribute;
							key += gkInstance.getDBID().toString();
						} else {
							key += (String) attribute;
						}
					}
				} else {
					key += "null";
				}
			} else {
				if (definingAttr.isInstanceTypeAttribute() && inferredInst.getAttributeValue(definingAttr.getName()) != null)
				{
					key += ((GKInstance) inferredInst.getAttributeValue(definingAttr.getName())).getDBID().toString();
				} else if (inferredInst.getAttributeValue(definingAttr.getName()) != null) 
				{
					key += inferredInst.getAttributeValue(definingAttr.getName());
				} else {
					key += "null";
				}
			}
		}
		return key;
	}

	/**
	 * This method returns true if the only parent Pathway of the incoming Event instance is Disease.
	 * Instances with only Disease as a parent will not be inferred. Those that are a member of Disease AND
	 * another Pathway will be inferred, but the Disease Pathway (and sub-Pathway) inference will be skipped.
	 * @param eventInst -- GKInstance that will be checked for parent Pathways.
	 * @return boolean -- true if only parent is Disease Pathway, false if not.
	 * @throws Exception -- Thrown by MySQLAdaptor.
	 */
	public static boolean onlyInDiseasePathway(GKInstance eventInst) throws Exception {
		Set<Long> topLevelPathwayDbIds = getTopLevelPathwayDbIds(eventInst);
		return topLevelPathwayDbIds.size() == 1 && topLevelPathwayDbIds.contains(DISEASE_PATHWAY_DB_ID);
	}

	/**
	 * Finds all 'hasEvent' referrals for the incoming Pathway instance. If there aren't any referrals via that attribute,
	 * then it is considered a TopLevelPathway. TopLevelPathway DbIds are added to a Set and returned. This method
	 * checks all Pathway referrals recursively up the Pathway hierarchy.
	 * @param pathway -- GKInstance that will be checked for 'hasEvent' referrals.
	 * @return -- Set<GKInstance> containing a list of all TopLevelPathway DbIds for incoming Event instance.
	 * @throws Exception -- Thrown by MySQLAdaptor.
	 */
	private static Set<Long> getTopLevelPathwayDbIds(GKInstance pathway) throws Exception {
		List<GKInstance> parentPathways = safeList(pathway.getReferers(hasEvent));
		if (parentPathways.isEmpty()) {
			return new HashSet<>(Arrays.asList(pathway.getDBID()));
		}

		Set<Long> topLevelPathwayDbIds = new HashSet<>();
		for (GKInstance parentPathway : parentPathways) {
			topLevelPathwayDbIds.addAll(getTopLevelPathwayDbIds(parentPathway));
		}

		return topLevelPathwayDbIds;
	}
	
	public static void setAdaptor(MySQLAdaptor dbAdaptor)
	{
		dba = dbAdaptor;
	}
	
	public static void setSpeciesInstance(GKInstance speciesInstCopy)
	{
		speciesInst = speciesInstCopy;
	}
	
	public static void setInstanceEdit(GKInstance instanceEditCopy) 
	{
		instanceEditInst = instanceEditCopy;
	}

	public static long getDiseasePathwayDbId() {
		return DISEASE_PATHWAY_DB_ID;
	}
}
