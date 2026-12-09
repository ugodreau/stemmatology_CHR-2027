<?xml version="1.0" encoding="UTF-8"?>
<xsl:stylesheet xmlns:xsl="http://www.w3.org/1999/XSL/Transform"
    xmlns:xs="http://www.w3.org/2001/XMLSchema"
    xmlns:math="http://www.w3.org/2005/xpath-functions/math"
    xmlns:tei="http://www.tei-c.org/ns/1.0"
    exclude-result-prefixes="xs math"
    version="3.0">
    
    <xsl:output method="text"></xsl:output>
    
    <xsl:template match="/">
        <xsl:variable name="doc" select="."/>
        
        <xsl:text>pres|abs </xsl:text>
        <xsl:value-of select="count($doc/descendant::tei:app[not(@type) and count(tei:rdg) = 2 and not(tei:rdg[@xml:id or @corresp])])"/>
        <xsl:text>&#xA;</xsl:text>
        <xsl:text>order </xsl:text>
        <xsl:value-of select="count($doc/descendant::tei:app[not(@type) and count(tei:rdg) = 2 and tei:rdg[@xml:id or @corresp]])"/>
        <xsl:text>&#xA;</xsl:text>
        <xsl:for-each select="distinct-values(descendant::tei:app/@type)">
            <xsl:variable name="type" select="."/>
            <xsl:value-of select="$type"/>
            <xsl:text> </xsl:text>
            <xsl:value-of select="count($doc/descendant::tei:app[@type = $type])"/>
            <xsl:text>&#xA;</xsl:text>
        </xsl:for-each>
        
        
        <xsl:for-each select="distinct-values(descendant::tei:app/@subtype)">
            <xsl:variable name="type" select="."/>
            <xsl:value-of select="$type"/>
            <xsl:text> </xsl:text>
            <xsl:value-of select="count($doc/descendant::tei:app[@subtype = $type])"/>
            <xsl:text>&#xA;</xsl:text>
        </xsl:for-each>
        
    </xsl:template>
    
</xsl:stylesheet>